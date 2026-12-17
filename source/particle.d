module particle;

import rsph_core.traits.physics_domain : isSPHDomain;

struct SPHParticle(D) if (isSPHDomain!D) {
    alias PhysicsDomain = D;

    D.Position position;
    D.Velocity velocity;
    D.Acceleration acceleration;
    D.Density density = 0;
    D.Pressure pressure = 0;
    D.SpecificInternalEnergy specificInternalEnergy = 0;

    D.Mass restMass;
    D.Density restMassDensity;

    this(D.Mass restMass, D.Density restMassDensity) {
        this.restMass = restMass;
        this.restMassDensity = restMassDensity;
    }
}

unittest {
    import model : Model;
    import rsph.config : Config;
    import rsph_core.generic.integrator : SemiImplicitEuler;
    import rsph_core.traits.particle : isSPHParticle;
    import rsph_cpu.device : CPU;
    import rsph_cpu.sph.config : build;
    import std.array : Appender;

    alias D = Model.PhysicsDomain;
    alias P = SPHParticle!D;
    static assert(isSPHParticle!P);
    static assert(is(P.PhysicsDomain == D));

    auto config = Config!(CPU, Model)(new CPU(), Model());
    auto runtime = config.build!(P, P[])();
    auto base = runtime.newBuilder();
    static assert(!__traits(hasMember, typeof(base), "build"));
    P particle;
    particle.restMass = 2.0;
    particle.restMassDensity = 1000.0;
    particle.position = D.Position(1, 2, 3);
    base.addParticle(particle);
    auto builder = base.withIntegrator(SemiImplicitEuler());
    auto first = builder.build();
    static assert(is(typeof(first.particles) == P[]));
    static assert(is(first.Particle == P));
    static assert(!__traits(compiles, first.addParticle(particle)));
    assert(first.particles.length == 1);
    assert(builder.build().particles.length == 0);

    auto second = builder.addParticle(particle).build();
    assert(first !is second);
    runtime.device.each(first.particles, (ref P p) { p.position.x += 1; });
    assert(first.particles[0].position.x == 2);
    assert(second.particles[0].position.x == 1);
    assert(first.particles[0].restMass == 2.0);
    assert(first.particles[0].restMassDensity == 1000.0);
    assert(first.particles[0].density == 0);

    struct TaggedParticle {
        P state;
        alias state this;
        uint id;
    }

    alias Storage = Appender!(TaggedParticle[]);
    auto tagged = config.build!(TaggedParticle, Storage)();
    TaggedParticle* slot;
    auto taggedBuilder = tagged.newBuilder()
        .addParticles(1, (size_t i, ref TaggedParticle p) {
            slot = &p;
            p.state = particle;
            p.id = 42;
        })
        .withIntegrator(SemiImplicitEuler());
    auto scene = taggedBuilder.build();
    auto other = taggedBuilder.addParticle(TaggedParticle(particle, 7)).build();
    static assert(is(tagged.Particle == TaggedParticle));
    static assert(is(typeof(scene.particles) == Storage));
    assert(scene.particles.data.length == 1);
    assert(slot is &scene.particles.data[0]);
    assert(other.particles.data.length == 1);
    assert(other.particles.data[0].id == 7);
    tagged.device.each(scene.particles, (ref TaggedParticle p) { p.density += p.restMass; });
    assert(scene.particles.data[0].density == 2.0);
    assert(scene.particles.data[0].id == 42);
    assert(scene.particles.data[0].position == particle.position);
}
