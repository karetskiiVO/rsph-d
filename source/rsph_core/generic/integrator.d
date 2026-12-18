module rsph_core.generic.integrator;

import rsph_core.traits.particle : isParticle, isRSPHParticle;

// TODO: Parametrise
struct SemiImplicitEuler {
    void integrate(P, Time)(ref P particle, Time dt) const
        if (isParticle!P && is(Time : P.PhysicsDomain.Time))
    {
        particle.velocity = particle.velocity + particle.acceleration * dt;
        particle.position = particle.position + particle.velocity * dt;
    }
}

/// Advance the initial state by dt using derivatives sampled at the start or midpoint.
struct RelativisticMidpoint {
    void integrate(P, Time)(ref P particle, ref const P sample, Time dt) const
        if (isRSPHParticle!P && is(Time : P.PhysicsDomain.Time))
    {
        particle.position += sample.velocity * dt;
        particle.conserved.momentum += sample.rates.momentum * dt;
        particle.conserved.energy += sample.rates.energy * dt;
    }
}
