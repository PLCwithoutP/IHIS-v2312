/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2020-2023 OpenCFD Ltd.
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

#include "StandardNeChemistryModel.H"
#include "neReactingMixture.H"
#include "UniformField.H"
#include "extrapolatedCalculatedFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ReactionThermo, class ThermoType>
const Foam::neReactingMixture<ThermoType>&
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::reactingMixture
(
    const ReactionThermo& thermo
)
{
    const auto* mixPtr =
        dynamic_cast<const neReactingMixture<ThermoType>*>
        (
            &thermo.composition()
        );

    if (!mixPtr)
    {
        FatalErrorInFunction
            << "Finite-rate chemistry needs a reacting mixture, but"
            << " thermoType/mixture is '"
            << thermo.subDict("thermoType").template
               getOrDefault<word>("mixture", "unknown")
            << "'." << nl
            << "    Set 'mixture neReactingMixture;' in thermophysicalProperties"
            << " (or set 'chemistry false;' for a frozen run)."
            << exit(FatalError);
    }

    return *mixPtr;
}

template<class ReactionThermo, class ThermoType>
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::StandardNeChemistryModel
(
    ReactionThermo& thermo
)
:
    BasicNeChemistryModel<ReactionThermo>(thermo),
    ODESystem(),
    Y_(this->thermo().composition().Y()),
    reactions_(reactingMixture(this->thermo())),
    specieThermo_(reactingMixture(this->thermo()).speciesData()),
    nSpecie_(Y_.size()),
    nReaction_(reactions_.size()),
    Treact_
    (
        BasicNeChemistryModel<ReactionThermo>::template getOrDefault<scalar>
        (
            "Treact",
            0.0
        )
    ),
    RR_(nSpecie_),
    c_(nSpecie_),
    dcdt_(nSpecie_),
    TVibCell_(SMALL),
    regulariseT_
    (
        BasicNeChemistryModel<ReactionThermo>::template getOrDefault<bool>
        (
            "chemistryTemperatureRegularization",
            false
        )
    ),
    regTmin_
    (
        BasicNeChemistryModel<ReactionThermo>::template getOrDefault<scalar>
        (
            "chemistryTmin",
            800.0
        )
    ),
    regEps_
    (
        BasicNeChemistryModel<ReactionThermo>::template getOrDefault<scalar>
        (
            "chemistryEpsilon",
            80.0
        )
    )
{
    if (regulariseT_ && (regEps_ <= 0 || regTmin_ < 0))
    {
        FatalIOErrorInFunction(*this)
            << "chemistryTemperatureRegularization needs chemistryEpsilon > 0"
            << " and chemistryTmin >= 0; got chemistryTmin = " << regTmin_
            << ", chemistryEpsilon = " << regEps_
            << exit(FatalIOError);
    }

    Info<< "StandardNeChemistryModel: chemistry temperature regularisation "
        << (regulariseT_ ? "ON" : "off");
    if (regulariseT_)
    {
        Info<< " (Tmin = " << regTmin_ << " K, epsilon = " << regEps_
            << " K; applied to Tf and Tb in kf/kr only)";
    }
    Info<< endl;

    // Create the fields for the chemistry sources
    forAll(RR_, fieldi)
    {
        RR_.set
        (
            fieldi,
            new volScalarField::Internal
            (
                IOobject
                (
                    "RR." + Y_[fieldi].name(),
                    this->mesh().time().timeName(),
                    this->mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                this->mesh(),
                dimensionedScalar(dimMass/dimVolume/dimTime, Zero)
            )
        );
    }

    // IHIS : molecular-weight additivity of every reaction.
    // A non-additive W set (e.g. W_N2 != 2*W_N) makes sum_s omega_s != 0,
    // i.e. a spurious mass source in the species equations with no
    // counterpart in continuity. Always a data error, hence fatal.
    scalar maxDeltaW = 0;
    forAll(reactions_, ri)
    {
        const neReaction<ThermoType>& R = reactions_[ri];

        scalar Wl = 0;
        scalar Wr = 0;
        forAll(R.lhs(), i)
        {
            Wl += R.lhs()[i].stoichCoeff*specieThermo_[R.lhs()[i].index].W();
        }
        forAll(R.rhs(), i)
        {
            Wr += R.rhs()[i].stoichCoeff*specieThermo_[R.rhs()[i].index].W();
        }

        const scalar deltaW = mag(Wr - Wl)/max(Wl, SMALL);
        maxDeltaW = max(maxDeltaW, deltaW);

        if (deltaW > 1e-10)
        {
            FatalErrorInFunction
                << "Reaction " << R.name() << " does not conserve mass:" << nl
                << "    sum(nu*W) lhs = " << Wl << ", rhs = " << Wr
                << ", relative difference " << deltaW << " > 1e-10." << nl
                << "    Make the species molWeight entries exactly additive"
                << " (e.g. W_N2 = 2*W_N)."
                << exit(FatalError);
        }
    }

    Info<< "StandardNeChemistryModel: Number of species = " << nSpecie_
        << " and reactions = " << nReaction_ << nl
        << "    molecular-weight balance: max |sum(nu*W)_rhs - sum(nu*W)_lhs|"
        << "/sum(nu*W)_lhs = " << maxDeltaW << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class ReactionThermo, class ThermoType>
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::
~StandardNeChemistryModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ReactionThermo, class ThermoType>
Foam::scalar
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::
controllingTemperature
(
    const neReaction<ThermoType>& R,
    const scalar TTR
) const
{
    const scalar TtrEff = max(TTR, SMALL);

    if (!R.twoTemperature())
    {
        return TtrEff;
    }

    const scalar alpha = R.alphaPark();

    if (alpha < 0.0 || alpha > 1.0)
    {
        FatalErrorInFunction
            << "Invalid alphaPark = " << alpha
            << " for reaction " << R.name() << nl
            << "alphaPark must be between 0 and 1."
            << exit(FatalError);
    }

    const scalar TvEff = max(TVibCell_, SMALL);

    return pow(TtrEff, alpha)*pow(TvEff, 1.0 - alpha);
}

template<class ReactionThermo, class ThermoType>
void Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::omega
(
    const scalarField& c,
    const scalar TTR,
    const scalar p,
    scalarField& dcdt
) const
{
    scalar pf, cf, pr, cr;
    label lRef, rRef;

    dcdt = Zero;

    forAll(reactions_, i)
    {
        const neReaction<ThermoType>& R = reactions_[i];

        scalar omegai = omega
        (
            R, c, TTR, p, pf, cf, lRef, pr, cr, rRef
        );

        forAll(R.lhs(), s)
        {
            const label si = R.lhs()[s].index;
            const scalar sl = R.lhs()[s].stoichCoeff;
            dcdt[si] -= sl*omegai;
        }

        forAll(R.rhs(), s)
        {
            const label si = R.rhs()[s].index;
            const scalar sr = R.rhs()[s].stoichCoeff;
            dcdt[si] += sr*omegai;
        }
    }
}


template<class ReactionThermo, class ThermoType>
Foam::scalar Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::omegaI
(
    const label index,
    const scalarField& c,
    const scalar TTR,
    const scalar p,
    scalar& pf,
    scalar& cf,
    label& lRef,
    scalar& pr,
    scalar& cr,
    label& rRef
) const
{
    const neReaction<ThermoType>& R = reactions_[index];
    scalar w = omega(R, c, TTR, p, pf, cf, lRef, pr, cr, rRef);
    return(w);
}


template<class ReactionThermo, class ThermoType>
Foam::scalar Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::omega
(
    const neReaction<ThermoType>& R,
    const scalarField& c,
    const scalar TTR,
    const scalar p,
    scalar& pf,
    scalar& cf,
    label& lRef,
    scalar& pr,
    scalar& cr,
    label& rRef
) const
{
    // kf at the (optionally regularised) Park controlling temperature Tf;
    // kr = kf(Tb)/Keq(Tb) at the (optionally regularised) TTR. With
    // regularisation off, Tf = controllingTemperature and Tb = TTR exactly.
    const scalar Tf = forwardTemperature(R, TTR);
    const scalar Tb = backwardTemperature(TTR);

    const scalar kf = R.kf(p, Tf, c);
    const scalar kr = R.kr(kf, p, Tb, c);

    pf = 1.0;
    pr = 1.0;

    const label Nl = R.lhs().size();
    const label Nr = R.rhs().size();

    label slRef = 0;
    lRef = R.lhs()[slRef].index;

    pf = kf;
    for (label s = 1; s < Nl; s++)
    {
        const label si = R.lhs()[s].index;

        if (c[si] < c[lRef])
        {
            const scalar exp = R.lhs()[slRef].exponent;
            pf *= pow(max(c[lRef], 0.0), exp);
            lRef = si;
            slRef = s;
        }
        else
        {
            const scalar exp = R.lhs()[s].exponent;
            pf *= pow(max(c[si], 0.0), exp);
        }
    }
    cf = max(c[lRef], 0.0);

    {
        const scalar exp = R.lhs()[slRef].exponent;
        if (exp < 1.0)
        {
            if (cf > SMALL)
            {
                pf *= pow(cf, exp - 1.0);
            }
            else
            {
                pf = 0.0;
            }
        }
        else
        {
            pf *= pow(cf, exp - 1.0);
        }
    }

    label srRef = 0;
    rRef = R.rhs()[srRef].index;

    // Find the matrix element and element position for the rhs
    pr = kr;
    for (label s = 1; s < Nr; s++)
    {
        const label si = R.rhs()[s].index;
        if (c[si] < c[rRef])
        {
            const scalar exp = R.rhs()[srRef].exponent;
            pr *= pow(max(c[rRef], 0.0), exp);
            rRef = si;
            srRef = s;
        }
        else
        {
            const scalar exp = R.rhs()[s].exponent;
            pr *= pow(max(c[si], 0.0), exp);
        }
    }
    cr = max(c[rRef], 0.0);

    {
        const scalar exp = R.rhs()[srRef].exponent;
        if (exp < 1.0)
        {
            if (cr>SMALL)
            {
                pr *= pow(cr, exp - 1.0);
            }
            else
            {
                pr = 0.0;
            }
        }
        else
        {
            pr *= pow(cr, exp - 1.0);
        }
    }

    return pf*cf - pr*cr;
}


template<class ReactionThermo, class ThermoType>
void Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::derivatives
(
    const scalar time,
    const scalarField& c,
    scalarField& dcdt
) const
{
    const scalar TTR = c[nSpecie_];
    const scalar p = c[nSpecie_ + 1];

    forAll(c_, i)
    {
        c_[i] = max(c[i], 0.0);
    }

    omega(c_, TTR, p, dcdt);

    // Constant pressure
    // dT/dt = ...
    scalar rho = 0.0;
    for (label i = 0; i < nSpecie_; i++)
    {
        const scalar W = specieThermo_[i].W();
        rho += W*c_[i];
    }
    scalar cp = 0.0;
    for (label i=0; i<nSpecie_; i++)
    {
        cp += c_[i]*specieThermo_[i].cpTR(p, TTR);
    }
    cp /= rho;

    scalar dT = 0.0;
    for (label i = 0; i < nSpecie_; i++)
    {
        const scalar hi = specieThermo_[i].ha(p, TTR);
        dT += hi*dcdt[i];
    }
    dT /= rho*cp;

    dcdt[nSpecie_] = -dT;

    // dp/dt = ...
    dcdt[nSpecie_ + 1] = 0.0;
}


template<class ReactionThermo, class ThermoType>
void Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::jacobian
(
    const scalar t,
    const scalarField& c,
    scalarField& dcdt,
    scalarSquareMatrix& dfdc
) const
{
    const scalar TTR = c[nSpecie_];
    const scalar p = c[nSpecie_ + 1];

    forAll(c_, i)
    {
        c_[i] = max(c[i], 0.0);
    }

    dfdc = Zero;

    // Length of the first argument must be nSpecie_
    omega(c_, TTR, p, dcdt);

    forAll(reactions_, ri)
    {
        const neReaction<ThermoType>& R = reactions_[ri];

        const scalar Tf = forwardTemperature(R, TTR);
        const scalar Tb = backwardTemperature(TTR);
        const scalar kf0 = R.kf(p, Tf, c_);
        const scalar kr0 = R.kr(kf0, p, Tb, c_);

        forAll(R.lhs(), j)
        {
            const label sj = R.lhs()[j].index;
            scalar kf = kf0;
            forAll(R.lhs(), i)
            {
                const label si = R.lhs()[i].index;
                const scalar el = R.lhs()[i].exponent;
                if (i == j)
                {
                    if (el < 1.0)
                    {
                        if (c_[si] > SMALL)
                        {
                            kf *= el*pow(c_[si], el - 1.0);
                        }
                        else
                        {
                            kf = 0.0;
                        }
                    }
                    else
                    {
                        kf *= el*pow(c_[si], el - 1.0);
                    }
                }
                else
                {
                    kf *= pow(c_[si], el);
                }
            }

            forAll(R.lhs(), i)
            {
                const label si = R.lhs()[i].index;
                const scalar sl = R.lhs()[i].stoichCoeff;
                dfdc(si, sj) -= sl*kf;
            }
            forAll(R.rhs(), i)
            {
                const label si = R.rhs()[i].index;
                const scalar sr = R.rhs()[i].stoichCoeff;
                dfdc(si, sj) += sr*kf;
            }
        }

        forAll(R.rhs(), j)
        {
            const label sj = R.rhs()[j].index;
            scalar kr = kr0;
            forAll(R.rhs(), i)
            {
                const label si = R.rhs()[i].index;
                const scalar er = R.rhs()[i].exponent;
                if (i == j)
                {
                    if (er < 1.0)
                    {
                        if (c_[si] > SMALL)
                        {
                            kr *= er*pow(c_[si], er - 1.0);
                        }
                        else
                        {
                            kr = 0.0;
                        }
                    }
                    else
                    {
                        kr *= er*pow(c_[si], er - 1.0);
                    }
                }
                else
                {
                    kr *= pow(c_[si], er);
                }
            }

            forAll(R.lhs(), i)
            {
                const label si = R.lhs()[i].index;
                const scalar sl = R.lhs()[i].stoichCoeff;
                dfdc(si, sj) += sl*kr;
            }
            forAll(R.rhs(), i)
            {
                const label si = R.rhs()[i].index;
                const scalar sr = R.rhs()[i].stoichCoeff;
                dfdc(si, sj) -= sr*kr;
            }
        }

        // Number-density dependence of Keq (Park1990). kr = kr(T, N(sum c)),
        // so the backward term kr*prod(c_r^e_r) of omega_r has the extra
        // derivative  -kr*prod(c_r^e_r) * dln(kr)/d(sum c)  with respect to
        // every species j. Zero (and skipped) for Park1985 and irreversible.
        const scalar dlnkr = R.dlnkrdcTotal(p, Tb, c_);

        if (dlnkr != 0)
        {
            scalar bwd = kr0;
            forAll(R.rhs(), i)
            {
                bwd *= pow(c_[R.rhs()[i].index], R.rhs()[i].exponent);
            }

            // d(omega_r)/dc_j, identical for all j
            const scalar dOmega = -bwd*dlnkr;

            for (label sj = 0; sj < nSpecie_; ++sj)
            {
                forAll(R.lhs(), i)
                {
                    dfdc(R.lhs()[i].index, sj) -=
                        R.lhs()[i].stoichCoeff*dOmega;
                }
                forAll(R.rhs(), i)
                {
                    dfdc(R.rhs()[i].index, sj) +=
                        R.rhs()[i].stoichCoeff*dOmega;
                }
            }
        }
    }

    // Calculate the dcdT elements numerically
    const scalar delta = 1.0e-3;

    omega(c_, TTR + delta, p, dcdt_);
    for (label i=0; i<nSpecie_; i++)
    {
        dfdc(i, nSpecie_) = dcdt_[i];
    }

    omega(c_, TTR - delta, p, dcdt_);
    for (label i=0; i<nSpecie_; i++)
    {
        dfdc(i, nSpecie_) = 0.5*(dfdc(i, nSpecie_) - dcdt_[i])/delta;
    }

    dfdc(nSpecie_, nSpecie_) = 0;
    dfdc(nSpecie_ + 1, nSpecie_) = 0;
}


template<class ReactionThermo, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::tc() const
{
    auto ttc = volScalarField::New
    (
        "tc",
        IOobject::NO_REGISTER,
        this->mesh(),
        dimensionedScalar(word::null, dimTime, SMALL),
        fvPatchFieldBase::extrapolatedCalculatedType()
    );
    scalarField& tc = ttc.ref();

    tmp<volScalarField> trho(this->thermo().rho());
    const scalarField& rho = trho();

    const scalarField& TTR = this->thermo().TTR();
    const scalarField& TVib = this->thermo().TVib();
    const scalarField& p = this->thermo().p();

    const label nReaction = reactions_.size();

    scalar pf, cf, pr, cr;
    label lRef, rRef;

    if (this->chemistry_)
    {
        forAll(rho, celli)
        {
            const scalar rhoi = rho[celli];
            const scalar Ti = TTR[celli];
            const scalar pi = p[celli];
            TVibCell_ = TVib[celli];

            scalar cSum = 0.0;

            for (label i=0; i<nSpecie_; i++)
            {
                c_[i] = rhoi*Y_[i][celli]/specieThermo_[i].W();
                cSum += c_[i];
            }

            forAll(reactions_, i)
            {
                const neReaction<ThermoType>& R = reactions_[i];

                omega(R, c_, Ti, pi, pf, cf, lRef, pr, cr, rRef);

                forAll(R.rhs(), s)
                {
                    tc[celli] += R.rhs()[s].stoichCoeff*pf*cf;
                }
            }

            tc[celli] = nReaction*cSum/tc[celli];
        }
    }

    ttc.ref().correctBoundaryConditions();

    return ttc;
}


template<class ReactionThermo, class ThermoType>
Foam::tmp<Foam::volScalarField>
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::Qdot() const
{
    auto tQdot = volScalarField::New
    (
        "Qdot",
        IOobject::NO_REGISTER,
        this->mesh_,
        dimensionedScalar(dimEnergy/dimVolume/dimTime, Zero)
    );

    if (this->chemistry_)
    {
        scalarField& Qdot = tQdot.ref();

        forAll(Y_, i)
        {
            forAll(Qdot, celli)
            {
                const scalar hi = specieThermo_[i].Hc();
                Qdot[celli] -= hi*RR_[i][celli];
            }
        }
        tQdot.ref().correctBoundaryConditions();
    }

    return tQdot;
}


template<class ReactionThermo, class ThermoType>
Foam::tmp<Foam::DimensionedField<Foam::scalar, Foam::volMesh>>
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::calculateRR
(
    const label ri,
    const label si
) const
{
    scalar pf, cf, pr, cr;
    label lRef, rRef;

    auto tRR = volScalarField::Internal::New
    (
        "RR",
        IOobject::NO_REGISTER,
        this->mesh(),
        dimensionedScalar(dimMass/dimVolume/dimTime, Zero)
    );
    auto& RR = tRR.ref();

    tmp<volScalarField> trho(this->thermo().rho());
    const scalarField& rho = trho();

    const scalarField& TTR = this->thermo().TTR();
    const scalarField& TVib = this->thermo().TVib();
    const scalarField& p = this->thermo().p();

    forAll(rho, celli)
    {
        const scalar rhoi = rho[celli];
        const scalar Ti = TTR[celli];
        const scalar pi = p[celli];
        TVibCell_ = TVib[celli];

        for (label i=0; i<nSpecie_; i++)
        {
            const scalar Yi = Y_[i][celli];
            c_[i] = rhoi*Yi/specieThermo_[i].W();
        }

        const scalar w = omegaI
        (
            ri,
            c_,
            Ti,
            pi,
            pf,
            cf,
            lRef,
            pr,
            cr,
            rRef
        );

        RR[celli] = w*specieThermo_[si].W();
    }

    return tRR;
}


template<class ReactionThermo, class ThermoType>
void Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::calculate()
{
    if (!this->chemistry_)
    {
        return;
    }

    tmp<volScalarField> trho(this->thermo().rho());
    const scalarField& rho = trho();

    const scalarField& TTR = this->thermo().TTR();
    const scalarField& TVib = this->thermo().TVib();
    const scalarField& p = this->thermo().p();

    forAll(rho, celli)
    {
        const scalar rhoi = rho[celli];
        const scalar Ti = TTR[celli];
        const scalar pi = p[celli];
        TVibCell_ = TVib[celli];

        for (label i=0; i<nSpecie_; i++)
        {
            const scalar Yi = Y_[i][celli];
            c_[i] = rhoi*Yi/specieThermo_[i].W();
        }

        omega(c_, Ti, pi, dcdt_);

        for (label i=0; i<nSpecie_; i++)
        {
            RR_[i][celli] = dcdt_[i]*specieThermo_[i].W();
        }
    }
}

template<class ReactionThermo, class ThermoType>
void Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::
calculateWithJacobianDiag
(
    const volScalarField::Internal& rho,
    PtrList<volScalarField::Internal>& dRRdRhoY,
    PtrList<volScalarField::Internal>& dRRdT
)
{
    if (!this->chemistry_)
    {
        FatalErrorInFunction
            << "Called with 'chemistry off' in chemistryProperties." << nl
            << "    IHIS must only call this when chemistry is active."
            << exit(FatalError);
    }

    // Allocate the outputs on the first call (kept by the caller afterwards)
    if (dRRdRhoY.size() != nSpecie_ || dRRdT.size() != nSpecie_)
    {
        dRRdRhoY.resize(nSpecie_);
        dRRdT.resize(nSpecie_);

        forAll(Y_, i)
        {
            dRRdRhoY.set
            (
                i,
                new volScalarField::Internal
                (
                    IOobject
                    (
                        "dRRdRhoY." + Y_[i].name(),
                        this->mesh().time().timeName(),
                        this->mesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        IOobject::NO_REGISTER
                    ),
                    this->mesh(),
                    dimensionedScalar(dimless/dimTime, Zero)
                )
            );
            dRRdT.set
            (
                i,
                new volScalarField::Internal
                (
                    IOobject
                    (
                        "dRRdT." + Y_[i].name(),
                        this->mesh().time().timeName(),
                        this->mesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        IOobject::NO_REGISTER
                    ),
                    this->mesh(),
                    dimensionedScalar
                    (
                        dimMass/dimVolume/dimTime/dimTemperature, Zero
                    )
                )
            );
        }
    }

    // Thermo state of the previous iteration (D4/D5): T, p, TVib at k
    const scalarField& TTR = this->thermo().TTR();
    const scalarField& TVib = this->thermo().TVib();
    const scalarField& p = this->thermo().p();

    // Locals, allocated once. Never pass the members c_ (length nSpecie_,
    // overwritten inside jacobian) or dcdt_ (overwritten by its FD T column).
    scalarField c(nSpecie_ + 2, Zero);
    scalarField dcdt(nSpecie_ + 2, Zero);
    scalarSquareMatrix J(nSpecie_ + 2, Zero);

    forAll(rho, celli)
    {
        // controllingTemperature() reads TVibCell_ (2T only; G4)
        TVibCell_ = TVib[celli];

        for (label i=0; i<nSpecie_; i++)
        {
            c[i] = rho[celli]*Y_[i][celli]/specieThermo_[i].W();
        }
        c[nSpecie_] = TTR[celli];
        c[nSpecie_ + 1] = p[celli];

        jacobian(0, c, dcdt, J);

        for (label i=0; i<nSpecie_; i++)
        {
            const scalar Wi = specieThermo_[i].W();
            RR_[i][celli] = dcdt[i]*Wi;          // [kg/m3/s]
            dRRdRhoY[i][celli] = J(i, i);         // d(omega_i)/d(rho Y_i) [1/s]
            dRRdT[i][celli] = Wi*J(i, nSpecie_);  // d(omega_i)/dT [kg/m3/s/K]
        }
    }
}


template<class ReactionThermo, class ThermoType>
template<class DeltaTType>
Foam::scalar Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::solve
(
    const DeltaTType& deltaT
)
{
    BasicNeChemistryModel<ReactionThermo>::correct();

    scalar deltaTMin = GREAT;

    if (!this->chemistry_)
    {
        return deltaTMin;
    }

    tmp<volScalarField> trho(this->thermo().rho());
    const scalarField& rho = trho();

    const scalarField& TTR = this->thermo().TTR();
    const scalarField& TVib = this->thermo().TVib();
    const scalarField& p = this->thermo().p();

    scalarField c0(nSpecie_);

    forAll(rho, celli)
    {
        scalar Ti = TTR[celli];

        if (Ti > Treact_)
        {
            const scalar rhoi = rho[celli];
            scalar pi = p[celli];
            TVibCell_ = TVib[celli];
            
            for (label i=0; i<nSpecie_; i++)
            {
                c_[i] = rhoi*Y_[i][celli]/specieThermo_[i].W();
                c0[i] = c_[i];
            }

            // Initialise time progress
            scalar timeLeft = deltaT[celli];

            // Calculate the chemical source terms
            while (timeLeft > SMALL)
            {
                scalar dt = timeLeft;
                this->solve(c_, Ti, pi, dt, this->deltaTChem_[celli]);
                timeLeft -= dt;
            }

            deltaTMin = min(this->deltaTChem_[celli], deltaTMin);

            this->deltaTChem_[celli] =
                min(this->deltaTChem_[celli], this->deltaTChemMax_);

            for (label i=0; i<nSpecie_; i++)
            {
                RR_[i][celli] =
                    (c_[i] - c0[i])*specieThermo_[i].W()/deltaT[celli];
            }
        }
        else
        {
            for (label i=0; i<nSpecie_; i++)
            {
                RR_[i][celli] = 0;
            }
        }
    }

    return deltaTMin;
}


template<class ReactionThermo, class ThermoType>
Foam::scalar Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::solve
(
    const scalar deltaT
)
{
    // Don't allow the time-step to change more than a factor of 2
    return min
    (
        this->solve<UniformField<scalar>>(UniformField<scalar>(deltaT)),
        2*deltaT
    );
}


template<class ReactionThermo, class ThermoType>
Foam::scalar Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::solve
(
    const scalarField& deltaT
)
{
    return this->solve<scalarField>(deltaT);
}

template<class ReactionThermo, class ThermoType>
Foam::word Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::reactionName
(
    const label reactionI
) const
{
    return reactions_[reactionI].name();
}

template<class ReactionThermo, class ThermoType>
Foam::string
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::reactionEquationString
(
    const neReaction<ThermoType>& R
) const
{
    OStringStream os;
    const speciesTable& species = R.species();

    forAll(R.lhs(), i)
    {
        if (i) os << " + ";

        const auto& sc = R.lhs()[i];

        if (mag(sc.stoichCoeff - 1.0) > SMALL)
        {
            os << sc.stoichCoeff;
        }

        os << species[sc.index];
    }

    os << " = ";

    forAll(R.rhs(), i)
    {
        if (i) os << " + ";

        const auto& sc = R.rhs()[i];

        if (mag(sc.stoichCoeff - 1.0) > SMALL)
        {
            os << sc.stoichCoeff;
        }

        os << species[sc.index];
    }

    return os.str();
}

template<class ReactionThermo, class ThermoType>
Foam::string Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::reactionEquation
(
    const label reactionI
) const
{
    return reactionEquationString(reactions_[reactionI]);
}

template<class ReactionThermo, class ThermoType>
Foam::tmp<Foam::volScalarField::Internal>
Foam::StandardNeChemistryModel<ReactionThermo, ThermoType>::calculateReactionOmega
(
    const label reactionI
) const
{
    scalar pf, cf, pr, cr;
    label lRef, rRef;

    auto tOmega = volScalarField::Internal::New
    (
        "reactionOmega",
        IOobject::NO_REGISTER,
        this->mesh(),
        dimensionedScalar(dimMoles/dimVolume/dimTime, Zero)
    );

    auto& omegaField = tOmega.ref();

    tmp<volScalarField> trho(this->thermo().rho());
    const scalarField& rho = trho();

    const scalarField& TTR = this->thermo().TTR();
    const scalarField& p   = this->thermo().p();

    forAll(rho, celli)
    {
        const scalar rhoi = rho[celli];
        const scalar Ti   = TTR[celli];
        const scalar pi   = p[celli];

        for (label i=0; i<nSpecie_; ++i)
        {
            const scalar Yi = Y_[i][celli];
            c_[i] = rhoi*Yi/specieThermo_[i].W();
        }

        omegaField[celli] = omegaI
        (
            reactionI,
            c_,
            Ti,
            pi,
            pf,
            cf,
            lRef,
            pr,
            cr,
            rRef
        );
    }

    return tOmega;
}
// ************************************************************************* //
