module rsph_core.generic.integrator;

import rsph_core.traits.particle : isParticle;

// TODO: Parametrise
struct SemiImplicitEuler {
    void integrate(P, Time)(ref P particle, Time dt) const
        if (isParticle!P && is(Time : P.PhysicsDomain.Time))
    {
        particle.velocity = particle.velocity + particle.acceleration * dt;
        particle.position = particle.position + particle.velocity * dt;
    }
}
