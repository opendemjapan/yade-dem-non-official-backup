// WARNING: This momentum equation does NOT account for the particle volume fraction (pFraction).
// The fluid volume is effectively reduced due to the presence of particles.
// To fully account for particle displacement,(1 - pFraction) needs to be accounted in Ueqn and pEqn
//
// TODO: Modify UEqn and pEqn consistently to include (1 - pFraction) scaling.



MRF.correctBoundaryVelocity(U);

    fvVectorMatrix UEqn
    (
        fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
      + MRF.DDt(rho, U)
      + turbulence->divDevRhoReff(rho, U)
     == 

        fvm::Sp(rho*uCoeff, U) // multiplied by rho to correct the dimmensions
        - fvc::Sp(rho*uCoeff, uParticle) // multiplied by rho to correct the dimmensions //TODO: Return to check the sign of this term
        // fvOptions(rho, U) // commented out for sake of simplicity
    );

    UEqn.relax();


    // fvOptions.constrain(UEqn);


// - Note: All the momentum predictor stuff hass been commented out
//just to simplify the code a bit in the development phase.


// volScalarField rAU(1.0/UEqn.A());
// surfaceScalarField rAUcf("Dp", fvc::interpolate(rAU));

// surfaceScalarField phiForces
// (
//    fvc::flux(rAU*uSource) + rAUf*(g & mesh.Sf())
// );

//     if (pimple.momentumPredictor())
//     {
//         solve
//         (
//             UEqn
//          ==
//             fvc::reconstruct
//             (
//                 (
//                     mixture.surfaceTensionForce()
//                   - ghf*fvc::snGrad(rho)
//                   - fvc::snGrad(p_rgh)
//                 ) * mesh.magSf()
//                 +
//                 phiForces/rAUf - fvc::snGrad(p)*mesh.magSf()
//             )
//         );

//         fvOptions.correct(U);
    // }
