/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

Class
    Foam::neReversibleReaction

Group
    grpSpecieReactions

Description
    Extension of neReaction handling reversible reactions, with the backward
    rate obtained at runtime from the equilibrium constant rather than from a
    separately fitted Arrhenius expression:

        k_b(T) = k_f(T) / Keq(T)

    evaluated in log space, since at low temperature k_f and Keq individually
    underflow while their ratio remains well scaled.

    Two-temperature note
    --------------------
    The forward rate is evaluated at whatever temperature the chemistry model
    supplies -- for a Park two-temperature dissociation that is the
    rate-controlling temperature Tf = T^alpha * Tv^(1-alpha). Detailed balance,
    however, holds at the translational-rotational temperature only, so the
    backward rate must be evaluated at TTR. The chemistry model is responsible
    for passing the correct temperature to each of kf() and kr().

    Equilibrium constant
    --------------------
    Keq is read as the five-coefficient curve fit

        ln Keq = A1 + A2*Z + A3*Z^2 + A4*Z^3 + A5*Z^4,      Z = 10000/T

    with Keq in mol/cm^3, converted internally to (kmol/m^3)^dn.

    NOTE the form. This is a plain quartic in Z. It is NOT
        A1/Z + A2 + A3*ln(Z) + A4*Z + A5*Z^2
    which is the Park1990 form (see below) and is wrong for these
    Park1985 coefficients --
    using it overestimates Keq by e^42 at 2000 K and e^366 at 300 K, which
    silently reduces the mechanism to an irreversible one.

    Verified against statistical mechanics for all five Park reactions over
    2000-20000 K, worst deviation 0.58 in ln Keq. See validate_Keq.py.

    Low-temperature branch
    ----------------------
    The quartic is a high-temperature correlation and diverges violently below
    roughly 1500 K, where the Z^4 term dominates and changes sign. Below
    KeqTmin the fit is replaced by the physically correct asymptote

        ln Keq = alpha - theta/T

    where theta is the reaction energy divided by R (dictionary entry
    KeqTheta) and alpha is set at construction so the two branches agree in
    value at KeqTmin. Accuracy of the continuation at 300 K is better than a
    factor of 5 for all five reactions.

    Selectable equilibrium model (equilibriumModel)
    ----------------------------------------------
    Park1985 (default, unchanged): the quartic above with KeqCoeffs.

    Park1990: Park, Nonequilibrium Hypersonic Aerothermodynamics (1990),
    as implemented in SU2-NEMO v8.6.0 (CSU2TCLib::ComputeKeqConstants):

        ln Keq = A0/Z + A1 + A2*ln(Z) + A3*Z + A4*Z^2,      Z = 10000/T

    with Keq in mol/cm^3 and A0..A4 interpolated in the local mixture number
    density N [1/cm^3] between six tabulated levels 1e14 .. 1e19:

        N   = NA * sum_i(c_i) * 1e-6,   c_i in kmol/m^3, NA per kmol
        w   = (N - N_i)/(N_i+1 - N_i),  A_j = A_j,i + w*(A_j,i+1 - A_j,i)

    KeqInterpolation linear (default): bounded linear interpolation over all
        five intervals, endpoint rows outside [1e14, 1e19], NA = 6.02214076e26.
    KeqInterpolation SU2: reproduces SU2 v8.6.0 exactly, including
        - 1e14 <= N < 1e15 held at the 1e14 row (no interpolation),
        - N < 1e14 mapped to the 1e19 row (SU2 stores the table index in an
          unsigned short; int(pwr) - 14 < 0 wraps to >= 5),
        - NA = 6.0221415e26 (SU2 AVOGAD_CONSTANT).
        Use only to reproduce SU2; the wrap is a defect, not physics.

    Number density is the state passed to kr(), i.e. the current chemistry
    sub-step state in neEulerImplicit and the iterate in IHIS. Only the first
    nSpecie entries of c are summed, so a state vector carrying T and p in
    its last two slots is safe.

    Park1990 low-temperature treatment (KeqLowTemperature)
    -----------------------------------------------------
    continuation (default): below KeqTmin (default 2000 K)

        ln Keq = alpha(N) - KeqTheta/T,
        alpha(N) = lnKeq_fit(KeqTmin, A(N)) + KeqTheta/KeqTmin

    i.e. the same C0 van 't Hoff asymptote used for Park1985, with alpha
    recomputed from the interpolated coefficients. Against rigid-rotor /
    harmonic-oscillator statistical mechanics this stays within 1.0 in ln Keq
    from 2000 K down to 300 K for all five air reactions and all six density
    rows (raw fit: up to 58). See verification/park_keq.py.

    none: the raw correlation at every T. This is SU2's behaviour, which is
        acceptable there only because SU2 evaluates Keq at the regularised
        temperature (>= ~802 K). Use with chemistryTemperatureRegularization.

    Required dictionary entries
    ---------------------------
        A, beta, Ta         forward Arrhenius, A in m^3/(kmol s)
        equilibriumModel    optional, Park1985 (default) | Park1990
      Park1985:
        KeqCoeffs           (A1 A2 A3 A4 A5)   [mandatory]
        KeqTheta            reaction energy / R, in K   [mandatory]
        KeqTmin             optional, default 2000 K
      Park1990:
        KeqTable            six rows of (A0 A1 A2 A3 A4), N = 1e14..1e19
                            [mandatory]
        KeqInterpolation    optional, linear (default) | SU2
        KeqLowTemperature   optional, continuation (default) | none
        KeqTheta            [mandatory with continuation]
        KeqTmin             optional, default 2000 K
      Both:
        alphaPark           optional, forward only
        twoTemperature      optional, default false. MUST be true for
                            alphaPark to have any effect.

    Mixing keys of the two models (KeqCoeffs with Park1990, KeqTable with
    Park1985) is a FatalIOError: it almost always means equilibriumModel was
    forgotten or mistyped.

    KeqCoeffs and KeqTheta are read with readEntry (fatal if absent) rather
    than getOrDefault, deliberately: a silently defaulted equilibrium constant
    is indistinguishable from a working one until the heat flux is wrong.

SourceFiles
    neReversibleReaction.C

\*---------------------------------------------------------------------------*/

#ifndef neReversibleReaction_H
#define neReversibleReaction_H

#include "neReaction.H"
#include "FixedList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class neReversibleReaction Declaration
\*---------------------------------------------------------------------------*/

template
<
    template<class> class ReactionType,
    class ReactionThermo,
    class ReactionRate
>
class neReversibleReaction
:
    public ReactionType<ReactionThermo>
{
    // Private Data
    //  NOTE: C++ initialises members in declaration order regardless of the
    //  order written in the initialiser list. Keep the two in step.

        //- Forward reaction rate
        ReactionRate    k_;

        //- Park rate-controlling temperature exponent. FORWARD ONLY.
        scalar          alphaPark_;

        //- Two-temperature switch for the forward rate
        bool            twoTemperature_;

        //- A1..A5 of the Keq curve fit (Park 1985, Table 1)
        FixedList<scalar, 5> KeqCoeffs_;

        //- Reaction energy / R [K], used for the low-T continuation
        scalar          KeqTheta_;

        //- Temperature below which the fit is replaced by alpha - theta/T
        scalar          KeqTmin_;

        //- Continuation constant, set at construction so branches match
        scalar          KeqAlpha_;

        //- Net change in moles, dn = sum(rhs) - sum(lhs)
        scalar          dn_;

        //- ln of the (mol/cm^3)^dn -> (kmol/m^3)^dn factor, = dn*ln(1000)
        scalar          lnKeqUnitFactor_;

        //- Equilibrium model: false = Park1985 (default), true = Park1990
        bool            park1990_;

        //- Park1990 coefficient table, rows N = 1e14 .. 1e19 [1/cm^3]
        FixedList<FixedList<scalar, 5>, 6> KeqTable_;

        //- Park1990 interpolation: false = bounded linear, true = SU2-exact
        bool            su2Interpolation_;

        //- Park1990 low-temperature continuation below KeqTmin
        bool            KeqContinuation_;


    // Private Static Member Functions

        //- Number density of Park1990 table row i [1/cm^3]
        static scalar KeqTableN(const label i)
        {
            static constexpr scalar N[6] = {1e14, 1e15, 1e16, 1e17, 1e18, 1e19};
            return N[i];
        }


    // Private Member Functions

        //- Set dn_, lnKeqUnitFactor_ and KeqAlpha_. Called by all constructors
        //- that do not simply copy an already-initialised object.
        void initKeq();

        //- Report the constructed Keq for this reaction to the log
        void reportKeq() const;

        //- Read and validate the Park1990 entries
        void readPark1990(const dictionary& dict);

        //- Mixture number density [1/cm^3] from the first nSpecie entries
        //- of c [kmol/m^3]
        inline scalar numberDensity(const scalarField& c) const;

        //- Park1990 coefficients at number density N [1/cm^3].
        //  dAdN returns dA_j/dN (zero where the interpolation is flat).
        void Park1990Coeffs
        (
            const scalar N,
            FixedList<scalar, 5>& A,
            FixedList<scalar, 5>& dAdN
        ) const;

        //- Park1990 raw fit, ln Keq in mol/cm^3, no unit factor
        static inline scalar lnKeqFit1990
        (
            const scalar T,
            const FixedList<scalar, 5>& A
        );

        //- Temperature at which the Park1990 fit is evaluated: T, or
        //- KeqTmin when the continuation branch is active
        inline scalar Park1990FitTemperature(const scalar T) const;

        //- ln of the equilibrium constant on a concentration basis,
        //- units (kmol/m^3)^dn, at number density N [1/cm^3] (ignored by
        //- Park1985).
        //  T MUST be the translational-rotational temperature (or its
        //  regularised value).
        scalar lnKeqN(const scalar T, const scalar N) const;

        //- ln Keq at the number density of the state c
        inline scalar lnKeq(const scalar T, const scalarField& c) const;

        //- No copy assignment
        void operator=
        (
            const neReversibleReaction
            <ReactionType, ReactionThermo, ReactionRate>&
        ) = delete;


public:

    //- Runtime type information
    TypeName("reversible");


    // Constructors

        //- Construct from components
        neReversibleReaction
        (
            const ReactionType<ReactionThermo>& reaction,
            const ReactionRate& reactionRate
        );

        //- Construct as copy given new speciesTable
        neReversibleReaction
        (
            const neReversibleReaction
            <ReactionType, ReactionThermo, ReactionRate>&,
            const speciesTable& species
        );

        //- Construct from dictionary
        neReversibleReaction
        (
            const speciesTable& species,
            const ReactionTable<ReactionThermo>& thermoDatabase,
            const dictionary& dict
        );

        //- Construct and return a clone
        virtual autoPtr<neReaction<ReactionThermo>> clone() const
        {
            return autoPtr<neReaction<ReactionThermo>>
            (
                new neReversibleReaction
                <ReactionType, ReactionThermo, ReactionRate>(*this)
            );
        }

        //- Construct and return a clone with new speciesTable
        virtual autoPtr<neReaction<ReactionThermo>> clone
        (
            const speciesTable& species
        ) const
        {
            return autoPtr<neReaction<ReactionThermo>>
            (
                new neReversibleReaction
                <ReactionType, ReactionThermo, ReactionRate>(*this, species)
            );
        }


    //- Destructor
    virtual ~neReversibleReaction() = default;


    // Member Functions

        //- Forward rate constant.
        //  T is whatever the chemistry model supplies: for a 2T dissociation
        //  reaction that is the Park rate-controlling temperature Tf.
        virtual scalar kf
        (
            const scalar p,
            const scalar T,
            const scalarField& c
        ) const;

        //- Backward rate constant, kb = kf(TTR)/Keq(TTR).
        //  T MUST be TTR. Never Tf.
        virtual scalar kr
        (
            const scalar p,
            const scalar T,
            const scalarField& c
        ) const;

        //- Backward rate constant given a forward rate.
        //  kfwd is DELIBERATELY IGNORED: in a two-temperature mechanism the
        //  caller's kfwd was evaluated at Tf, but detailed balance holds at
        //  TTR only, so kf is recomputed here at the supplied T.
        //  Do not "optimise" this to kfwd/Keq.
        virtual scalar kr
        (
            const scalar kfwd,
            const scalar p,
            const scalar T,
            const scalarField& c
        ) const;

        //- d(ln kr)/d(sum_i c_i) at fixed T [m^3/kmol]. Zero for Park1985.
        virtual scalar dlnkrdcTotal
        (
            const scalar p,
            const scalar T,
            const scalarField& c
        ) const;

        //- Write
        virtual void write(Ostream&) const;

        virtual scalar alphaPark() const { return alphaPark_; }

        virtual bool twoTemperature() const { return twoTemperature_; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "neReversibleReaction.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //