module rsph_core.generic.sph;

import rsph_core.traits.model;
import rsph_core.traits.particle;
import rsph_core.traits.physics_domain;

/// Adds m[j] * W(r[i] - r[j], h) to density using the model's fixed smoothing length.
void updateDensity(D, Particle, Model)(ref const Model model, ref Particle particle, ref const Particle neighbour)
    if (isSPHParticle!(Particle) && isModel!(Model))
{
    auto weight = model.kernel.value(particle.position - neighbour.position, model.h);

    particle.density = particle.density + neighbour.restMass * weight;
}

/// Updates pressure using the model's equation of state.
void calcPressure(D, Particle, Model)(ref const Model model, ref Particle particle)
    if (isSPHParticle!(Particle) && isSPHModel!(Model))
{
    particle.pressure = model.equationOfState.pressure(particle.density, particle.restMassDensity, particle.specificInternalEnergy);
}

/// Adds the Newtonian pressure contribution from one neighbour to particle acceleration.
/// Uses the sum of each particle's pressure divided by its squared density. Densities must be positive.
void calcInternalAcceleration(D, Particle, Model)(ref const Model model, ref Particle particle, ref const Particle neighbour)
    if (isSPHParticle!(Particle) && isSPHModel!(Model))
{
    auto particleFactor = particle.pressure / particle.density / particle.density;
    auto neighbourFactor = neighbour.pressure / neighbour.density / neighbour.density;
    auto pressureFactor = particleFactor + neighbourFactor;

    auto gradient = model.kernel.gradient(particle.position - neighbour.position, model.h);

    particle.acceleration = particle.acceleration - gradient * (neighbour.restMass * pressureFactor);
}

/// Adds mu * m[j]/(rho[i]*rho[j]) * (v[j]-v[i]) * viscosityLaplacian to acceleration.
/// Dynamic viscosity must be nonnegative. Densities and smoothing length must be positive.
void calcViscosityAcceleration(D, P, M, V)(ref const M model, ref P particle, ref const P neighbour, V dynamicViscosity)
    if (isSPHParticle!(P) && isModel!(M))
{
    auto laplacian = model.kernel.viscosityLaplacian(particle.position - neighbour.position, model.h);
    auto viscosityFactor = dynamicViscosity / particle.density / neighbour.density;

    particle.acceleration = particle.acceleration + laplacian * neighbour.restMass * viscosityFactor * (neighbour.velocity - particle.velocity);
}

struct TimeStepState(Scalar) {
    Scalar maxSoundSpeed = 0;
    Scalar maxSpeed = 0;
    Scalar maxAcceleration = 0;
    Scalar maxKinematicViscosity = 0;
}

struct TimeStepConfig(Scalar, Time) {
    Time maxDt;
    Scalar cfl = 0.25;
    Scalar accelerationFactor = 0.25;
    Scalar viscosityFactor = 0.125;
}

/// Returns min(maxDt, cfl*h/(c+v), accelerationFactor*sqrt(h/a), viscosityFactor*h^2/nu).
/// Inputs must be finite. Smoothing length and configuration values must be positive.
/// State values must be nonnegative. Zero rates add no limit.
D.Time calcDt(D)(D.Length h, TimeStepState!(D.Length) state, TimeStepConfig!(D.Length, D.Time) config)
    if (isPhysicsDomain!D)
{
    import std.exception : enforce;
    import std.math : isFinite, sqrt;

    enforce(h > 0 && isFinite(h), "Invalid smoothing length");
    foreach (factor; config.tupleof)
        enforce(factor > 0 && isFinite(factor), "Invalid time step factor");
    foreach (rate; state.tupleof)
        enforce(rate >= 0 && isFinite(rate), "Invalid SPH time step state");

    auto dt = config.maxDt;
    auto signalSpeed = state.maxSoundSpeed + state.maxSpeed;

    if (signalSpeed > 0) {
        auto acousticDt = config.cfl * (h / signalSpeed);
        if (acousticDt < dt) dt = acousticDt;
    }

    if (state.maxAcceleration > 0) {
        auto accelerationDt = config.accelerationFactor * sqrt(h / state.maxAcceleration);
        if (accelerationDt < dt) dt = accelerationDt;
    }

    if (state.maxKinematicViscosity > 0) {
        auto viscousDt = config.viscosityFactor * h * (h / state.maxKinematicViscosity);
        if (viscousDt < dt) dt = viscousDt;
    }

    enforce(dt > 0, "SPH time step underflow");
    return dt;
}

unittest {
    import model : Model;
    import std.exception : assertThrown;
    import std.math : isClose;

    alias D = Model.PhysicsDomain;
    auto config = TimeStepConfig!(double, double)(maxDt: 1, cfl: 0.2);
    TimeStepState!double state;
    assert(calcDt!D(1, state, config) == 1);
    state.maxSoundSpeed = 3;
    state.maxSpeed = 1;
    assert(isClose(calcDt!D(1, state, config), 0.05));
    state.maxAcceleration = 100;
    assert(isClose(calcDt!D(1, state, config), 0.025));
    state.maxKinematicViscosity = 10;
    assert(isClose(calcDt!D(1, state, config), 0.0125));
    state.maxSpeed = double.nan;
    assertThrown!Exception(calcDt!D(1, state, config));
}
