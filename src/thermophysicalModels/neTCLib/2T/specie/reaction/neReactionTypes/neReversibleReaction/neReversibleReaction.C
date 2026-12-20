/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "neReversibleReaction.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
void Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::
initKeq()
{
    // Change in moles across the reaction
    dn_ = 0.0;

    for (const auto& sc : this->rhs())
    {
        dn_ += sc.stoichCoeff;
    }

    for (const auto& sc : this->lhs())
    {
        dn_ -= sc.stoichCoeff;
    }

    // Park's fits give Keq on a mol/cm^3 basis; OpenFOAM concentrations are
    // kmol/m^3. 1 mol/cm^3 = 1e3 kmol/m^3, hence a factor 1000^dn.
    lnKeqUnitFactor_ = dn_*Foam::log(1000.0);

    // Continuation constant: match the two branches in value at KeqTmin,
    //   fit(Tmin) = alpha - theta/Tmin
    const scalar Tm = max(KeqTmin_, SMALL);
    const scalar Zm = 10000.0/Tm;

    const scalar fitAtTmin =
        KeqCoeffs_[0]
      + KeqCoeffs_[1]*Zm
      + KeqCoeffs_[2]*Zm*Zm
      + KeqCoeffs_[3]*Zm*Zm*Zm
      + KeqCoeffs_[4]*Zm*Zm*Zm*Zm;

    KeqAlpha_ = fitAtTmin + KeqTheta_/Tm;
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
void Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::
reportKeq() const
{
    // Printed once per reaction at construction. This exists so that a
    // wrong or defaulted equilibrium constant is visible in the log instead
    // of showing up months later as a wrong wall heat flux.
    const scalarField cDummy(0);

    if (!park1990_)
    {
        // Park1985: output unchanged from the original implementation
        const scalar lnkb300  = k_.logk(0.0, 300.0,  cDummy) - lnKeqN(300.0, 0);
        const scalar lnkb4000 = k_.logk(0.0, 4000.0, cDummy) - lnKeqN(4000.0, 0);

        Info<< "    " << this->name()
            << ": dn = " << dn_
            << ", lnKeq(300) = " << lnKeqN(300.0, 0)
            << ", lnKeq(4000) = " << lnKeqN(4000.0, 0)
            << ", ln kb(300) = " << lnkb300
            << ", ln kb(4000) = " << lnkb4000 << endl;

        return;
    }

    Info<< "    " << this->name()
        << ": Park1990, KeqInterpolation "
        << (su2Interpolation_ ? "SU2" : "linear")
        << ", KeqLowTemperature "
        << (KeqContinuation_ ? "continuation" : "none");

    if (KeqContinuation_)
    {
        Info<< " (KeqTmin = " << KeqTmin_ << ", KeqTheta = " << KeqTheta_ << ")";
    }

    Info<< ", dn = " << dn_ << endl;

    for (const scalar N : {1e16, 1e18})
    {
        Info<< "        N = " << N << " 1/cm^3"
            << ": lnKeq(300) = " << lnKeqN(300.0, N)
            << ", lnKeq(4000) = " << lnKeqN(4000.0, N)
            << ", ln kb(300) = " << k_.logk(0.0, 300.0, cDummy) - lnKeqN(300.0, N)
            << ", ln kb(4000) = " << k_.logk(0.0, 4000.0, cDummy) - lnKeqN(4000.0, N)
            << endl;
    }

    if (!KeqContinuation_)
    {
        Info<< "        NOTE: raw Park1990 correlation at all T. It is off by up"
            << " to e^58 below 1000 K; use only with"
            << " chemistryTemperatureRegularization." << endl;
    }
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
void Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::readPark1990
(
    const dictionary& dict
)
{
    // Keys belonging to the other model: refuse rather than silently ignore
    if (dict.found("KeqCoeffs"))
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << this->name() << ": KeqCoeffs is a Park1985 entry"
            << " but equilibriumModel is Park1990." << nl
            << "Park1990 reads its coefficients from KeqTable."
            << exit(FatalIOError);
    }

    if (!dict.found("KeqTable"))
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << this->name() << ": equilibriumModel Park1990"
            << " requires KeqTable, six rows of (A0 A1 A2 A3 A4) for"
            << " N = 1e14 1e15 1e16 1e17 1e18 1e19 1/cm^3."
            << exit(FatalIOError);
    }

    List<scalarList> table;
    dict.readEntry("KeqTable", table);

    if (table.size() != 6)
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << this->name() << ": KeqTable has "
            << table.size() << " rows, expected 6"
            << " (N = 1e14 .. 1e19 1/cm^3)."
            << exit(FatalIOError);
    }

    forAll(table, i)
    {
        if (table[i].size() != 5)
        {
            FatalIOErrorInFunction(dict)
                << "Reaction " << this->name() << ": KeqTable row " << i
                << " (N = " << KeqTableN(i) << ") has " << table[i].size()
                << " coefficients, expected 5 (A0 A1 A2 A3 A4)."
                << exit(FatalIOError);
        }

        for (label j = 0; j < 5; ++j)
        {
            if (!std::isfinite(table[i][j]))
            {
                FatalIOErrorInFunction(dict)
                    << "Reaction " << this->name() << ": KeqTable row " << i
                    << " coefficient " << j << " is not finite."
                    << exit(FatalIOError);
            }
            KeqTable_[i][j] = table[i][j];
        }
    }

    const word interp(dict.getOrDefault<word>("KeqInterpolation", "linear"));

    if (interp == "linear")
    {
        su2Interpolation_ = false;
    }
    else if (interp == "SU2")
    {
        su2Interpolation_ = true;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << this->name() << ": unknown KeqInterpolation "
            << interp << nl << "Valid options: (linear SU2)"
            << exit(FatalIOError);
    }

    const word lowT
    (
        dict.getOrDefault<word>("KeqLowTemperature", "continuation")
    );

    if (lowT == "continuation")
    {
        KeqContinuation_ = true;

        // Mandatory for the same reason as in Park1985
        dict.readEntry("KeqTheta", KeqTheta_);
        KeqTmin_ = dict.getOrDefault<scalar>("KeqTmin", 2000.0);
    }
    else if (lowT == "none")
    {
        KeqContinuation_ = false;
        dict.readIfPresent("KeqTheta", KeqTheta_);
        KeqTmin_ = dict.getOrDefault<scalar>("KeqTmin", 2000.0);
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << this->name() << ": unknown KeqLowTemperature "
            << lowT << nl << "Valid options: (continuation none)"
            << exit(FatalIOError);
    }

    if (KeqTmin_ < SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "KeqTmin must be positive for reaction " << this->name()
            << exit(FatalIOError);
    }

    if (KeqTheta_ < 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "KeqTheta must be positive (reaction energy / R, in K)"
            << " for reaction " << this->name() << nl
            << "Got " << KeqTheta_
            << exit(FatalIOError);
    }
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
inline Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::numberDensity
(
    const scalarField& c
) const
{
    // Only the species slots: the ODE state vector may carry T and p behind
    // them, and those must never enter the number density.
    const label n = min(c.size(), this->species().size());

    scalar cSum = 0;
    for (label i = 0; i < n; ++i)
    {
        cSum += max(c[i], scalar(0));
    }

    // NA [1/kmol] * 1e-6: kmol/m^3 -> 1/cm^3
    const scalar NA = su2Interpolation_ ? 6.0221415e26 : 6.02214076e26;

    return NA*1e-6*cSum;
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
void Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::Park1990Coeffs
(
    const scalar N,
    FixedList<scalar, 5>& A,
    FixedList<scalar, 5>& dAdN
) const
{
    dAdN = scalar(0);

    if (su2Interpolation_)
    {
        // SU2 v8.6.0 CSU2TCLib::ComputeKeqConstants, reproduced on signed
        // integers. SU2: unsigned short pwr = floor(log10(N));
        //               unsigned short iIndex = int(pwr) - 14;
        // iIndex <= 0 -> row 0; iIndex >= 5 -> row 5; a negative value wraps
        // to a large unsigned one, so N < 1e14 also gives row 5.
        if (!(N > 0))
        {
            A = KeqTable_[5];
            return;
        }

        const scalar pwr = std::floor(std::log10(N));

        if (pwr < 14 || pwr >= 19)
        {
            A = KeqTable_[5];
            return;
        }

        if (pwr < 15)
        {
            A = KeqTable_[0];
            return;
        }

        const label i = label(pwr) - 14;          // 1 .. 4
        scalar t1 = 1;
        for (label k = 0; k < label(pwr); ++k)
        {
            t1 *= 10.0;
        }
        const scalar t2 = 10.0*t1;

        for (label j = 0; j < 5; ++j)
        {
            dAdN[j] = (KeqTable_[i+1][j] - KeqTable_[i][j])/(t2 - t1);
            A[j] = dAdN[j]*(N - t1) + KeqTable_[i][j];
        }

        return;
    }

    // Bounded linear interpolation in N over all five intervals.
    // !(N > Nmin) also catches NaN.
    if (!(N > KeqTableN(0)))
    {
        A = KeqTable_[0];
        return;
    }

    if (N >= KeqTableN(5))
    {
        A = KeqTable_[5];
        return;
    }

    label i = 0;
    while (i < 4 && N >= KeqTableN(i+1))
    {
        ++i;
    }

    const scalar dN = KeqTableN(i+1) - KeqTableN(i);
    const scalar w = (N - KeqTableN(i))/dN;

    for (label j = 0; j < 5; ++j)
    {
        const scalar dA = KeqTable_[i+1][j] - KeqTable_[i][j];
        A[j] = KeqTable_[i][j] + w*dA;
        dAdN[j] = dA/dN;
    }
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
inline Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::lnKeqFit1990
(
    const scalar T,
    const FixedList<scalar, 5>& A
)
{
    // ln Keq = A0/Z + A1 + A2 ln Z + A3 Z + A4 Z^2,  Z = 1e4/T, T > 0
    const scalar Z = 1e4/T;
    return A[0]/Z + A[1] + A[2]*Foam::log(Z) + A[3]*Z + A[4]*Z*Z;
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
inline Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::Park1990FitTemperature
(
    const scalar T
) const
{
    const scalar Teff = max(T, SMALL);
    return (KeqContinuation_ && Teff < KeqTmin_) ? KeqTmin_ : Teff;
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
inline Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::lnKeq
(
    const scalar T,
    const scalarField& c
) const
{
    if (!park1990_)
    {
        return lnKeqN(T, 0);
    }

    return lnKeqN(T, numberDensity(c));
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::lnKeqN
(
    const scalar T,
    const scalar N
) const
{
    const scalar Teff = max(T, SMALL);

    if (park1990_)
    {
        FixedList<scalar, 5> A;
        FixedList<scalar, 5> dAdN;
        Park1990Coeffs(N, A, dAdN);

        if (KeqContinuation_ && Teff < KeqTmin_)
        {
            // C0 van 't Hoff asymptote, alpha from the interpolated fit
            const scalar alpha = lnKeqFit1990(KeqTmin_, A) + KeqTheta_/KeqTmin_;
            return lnKeqUnitFactor_ + alpha - KeqTheta_/Teff;
        }

        return lnKeqUnitFactor_ + lnKeqFit1990(Teff, A);
    }

    // Park1985 (unchanged)

    if (Teff >= KeqTmin_)
    {
        const scalar Z = 10000.0/Teff;

        // Quartic in Z. See the class header before changing this.
        return
            lnKeqUnitFactor_
          + KeqCoeffs_[0]
          + KeqCoeffs_[1]*Z
          + KeqCoeffs_[2]*Z*Z
          + KeqCoeffs_[3]*Z*Z*Z
          + KeqCoeffs_[4]*Z*Z*Z*Z;
    }

    // Low-temperature asymptote. The quartic diverges below ~1500 K (the Z^4
    // term dominates and flips sign); ln Keq -> alpha - theta/T is the correct
    // leading behaviour and is continuous with the fit at KeqTmin by
    // construction of KeqAlpha_.
    return lnKeqUnitFactor_ + KeqAlpha_ - KeqTheta_/Teff;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::
neReversibleReaction
(
    const ReactionType<ReactionThermo>& reaction,
    const ReactionRate& k
)
:
    ReactionType<ReactionThermo>(reaction),
    k_(k),
    alphaPark_(-1.0),
    twoTemperature_(false),
    KeqCoeffs_(Zero),
    KeqTheta_(0.0),
    KeqTmin_(2000.0),
    KeqAlpha_(0.0),
    dn_(0.0),
    lnKeqUnitFactor_(0.0),
    park1990_(false),
    KeqTable_(FixedList<scalar, 5>(Zero)),
    su2Interpolation_(false),
    KeqContinuation_(true)
{
    initKeq();
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::
neReversibleReaction
(
    const speciesTable& species,
    const ReactionTable<ReactionThermo>& thermoDatabase,
    const dictionary& dict
)
:
    ReactionType<ReactionThermo>(species, thermoDatabase, dict),
    k_(species, dict),
    alphaPark_(dict.getOrDefault<scalar>("alphaPark", -1.0)),
    twoTemperature_(dict.getOrDefault<bool>("twoTemperature", false)),
    KeqCoeffs_(Zero),
    KeqTheta_(0.0),
    KeqTmin_(2000.0),
    KeqAlpha_(0.0),
    dn_(0.0),
    lnKeqUnitFactor_(0.0),
    park1990_(false),
    KeqTable_(FixedList<scalar, 5>(Zero)),
    su2Interpolation_(false),
    KeqContinuation_(true)
{
    const word model(dict.getOrDefault<word>("equilibriumModel", "Park1985"));

    if (model == "Park1990")
    {
        park1990_ = true;
        readPark1990(dict);
    }
    else if (model == "Park1985")
    {
        for (const word key : {"KeqTable", "KeqInterpolation", "KeqLowTemperature"})
        {
            if (dict.found(key))
            {
                FatalIOErrorInFunction(dict)
                    << "Reaction " << this->name() << ": " << key
                    << " is a Park1990 entry but equilibriumModel is"
                    << " Park1985 (the default)." << nl
                    << "Add 'equilibriumModel Park1990;' or remove " << key
                    << exit(FatalIOError);
            }
        }

        // Mandatory. Never getOrDefault: a silently defaulted equilibrium
        // constant produces a plausible-looking but irreversible mechanism.
        dict.readEntry("KeqCoeffs", KeqCoeffs_);
        dict.readEntry("KeqTheta", KeqTheta_);

        KeqTmin_ = dict.getOrDefault<scalar>("KeqTmin", 2000.0);

        if (KeqTmin_ < SMALL)
        {
            FatalIOErrorInFunction(dict)
                << "KeqTmin must be positive for reaction " << this->name()
                << exit(FatalIOError);
        }

        if (KeqTheta_ < 0.0)
        {
            FatalIOErrorInFunction(dict)
                << "KeqTheta must be positive (reaction energy / R, in K)"
                << " for reaction " << this->name() << nl
                << "Got " << KeqTheta_
                << exit(FatalIOError);
        }
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Reaction " << this->name() << ": unknown equilibriumModel "
            << model << nl << "Valid options: (Park1985 Park1990)"
            << exit(FatalIOError);
    }

    // For Park1990 KeqCoeffs_ stay zero, so KeqAlpha_ set here is unused;
    // its alpha depends on N and is formed at run time in lnKeqN().
    initKeq();

    // Consistency check. The change in moles is available two independent
    // ways: from the stoichiometric coefficients, and from the reaction
    // thermo assembled by neReaction::setThermo() as Y()/W().
    const scalar nmThermo = this->Y()/this->W();

    if (mag(nmThermo - dn_) > 1e-6*max(mag(dn_), 1.0))
    {
        WarningInFunction
            << "Reaction " << this->name() << ": change in moles from"
            << " stoichiometry (" << dn_ << ") disagrees with the"
            << " reaction thermo (" << nmThermo << ")." << nl
            << "The equilibrium constant will be inconsistent." << endl;
    }

    reportKeq();
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::
neReversibleReaction
(
    const neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>& rr,
    const speciesTable& species
)
:
    ReactionType<ReactionThermo>(rr, species),
    k_(rr.k_),
    alphaPark_(rr.alphaPark_),
    twoTemperature_(rr.twoTemperature_),
    KeqCoeffs_(rr.KeqCoeffs_),
    KeqTheta_(rr.KeqTheta_),
    KeqTmin_(rr.KeqTmin_),
    KeqAlpha_(rr.KeqAlpha_),
    dn_(rr.dn_),
    lnKeqUnitFactor_(rr.lnKeqUnitFactor_),
    park1990_(rr.park1990_),
    KeqTable_(rr.KeqTable_),
    su2Interpolation_(rr.su2Interpolation_),
    KeqContinuation_(rr.KeqContinuation_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::kf
(
    const scalar p,
    const scalar T,
    const scalarField& c
) const
{
    return k_(p, T, c);
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::kr
(
    const scalar p,
    const scalar T,
    const scalarField& c
) const
{
    // Log space throughout. At a 300 K wall a dissociation kf is O(1e-149)
    // and Keq is O(1e-164); forming either explicitly and dividing invites
    // underflow, and any floor placed on Keq silently destroys recombination.
    const scalar lnkb = k_.logk(p, T, c) - lnKeq(T, c);

    return Foam::exp(min(lnkb, 300.0));
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::kr
(
    const scalar kfwd,
    const scalar p,
    const scalar T,
    const scalarField& c
) const
{
    return kr(p, T, c);   // kfwd intentionally unused, see header
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
Foam::scalar
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::dlnkrdcTotal
(
    const scalar p,
    const scalar T,
    const scalarField& c
) const
{
    if (!park1990_)
    {
        return 0.0;
    }

    // kf does not depend on c, so d ln kr = -d ln Keq. Keq depends on c only
    // through N = NA*1e-6*sum(c); in the continuation branch only alpha(N),
    // i.e. the fit at KeqTmin, depends on N.
    const scalar N = numberDensity(c);

    FixedList<scalar, 5> A;
    FixedList<scalar, 5> dAdN;
    Park1990Coeffs(N, A, dAdN);

    const scalar Z = 1e4/Park1990FitTemperature(T);
    const scalar dlnKdN =
        dAdN[0]/Z + dAdN[1] + dAdN[2]*Foam::log(Z) + dAdN[3]*Z + dAdN[4]*Z*Z;

    const scalar NA = su2Interpolation_ ? 6.0221415e26 : 6.02214076e26;

    return -dlnKdN*NA*1e-6;
}


template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
void
Foam::neReversibleReaction<ReactionType, ReactionThermo, ReactionRate>::write
(
    Ostream& os
) const
{
    ReactionType<ReactionThermo>::write(os);
    k_.write(os);

    if (alphaPark_ > 0)
    {
        os.writeEntry("alphaPark", alphaPark_);
    }

    os.writeEntry("twoTemperature", twoTemperature_);

    if (park1990_)
    {
        os.writeEntry("equilibriumModel", word("Park1990"));
        os.writeEntry("KeqTable", KeqTable_);
        os.writeEntry
        (
            "KeqInterpolation",
            word(su2Interpolation_ ? "SU2" : "linear")
        );
        os.writeEntry
        (
            "KeqLowTemperature",
            word(KeqContinuation_ ? "continuation" : "none")
        );
        if (KeqContinuation_)
        {
            os.writeEntry("KeqTheta", KeqTheta_);
            os.writeEntry("KeqTmin", KeqTmin_);
        }
        return;
    }

    os.writeEntry("KeqCoeffs", KeqCoeffs_);
    os.writeEntry("KeqTheta", KeqTheta_);
    os.writeEntry("KeqTmin", KeqTmin_);
}


// ************************************************************************* //