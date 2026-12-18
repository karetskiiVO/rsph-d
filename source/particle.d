module particle;

import rsph_core.traits.physics_domain : isSPHDomain;

/// Particle state for Newtonian SPH.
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

/// Special-relativistic SPH particle with the same primitive fields as SPHParticle.
struct RSPHParticle(D) if (isSPHDomain!D) {
    SPHParticle!D state;
    alias state this;

    /// Canonical momentum S and total energy e per unit rest mass, including rest energy.
    struct Conserved {
        D.Velocity momentum;
        D.SpecificInternalEnergy energy = 0;
    }

    /// Derivatives dS/dt and de/dt. Reset to Rates.init before each neighbour pass.
    struct Rates {
        D.Acceleration momentum;
        typeof(D.SpecificInternalEnergy.init / D.Time.init) energy = 0;
    }

    Conserved conserved; /// Relativistic state advanced by the integrator.
    Rates rates;         /// Accumulated contributions from neighbours.

    this(D.Mass restMass, D.Density restMassDensity) {
        state = SPHParticle!D(restMass, restMassDensity);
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
    static assert(!isRSPHParticle!P);
    static assert(!__traits(hasMember, P, "conserved") && !__traits(hasMember, P, "rates"));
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
    static assert(isSPHParticle!TaggedParticle);
    static assert(!isRSPHParticle!TaggedParticle);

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

version (unittest) {
    import model : Model, ModelWithEOS;
    import rsph_core.generic.rsph;
    import rsph_core.traits.particle : isRSPHParticle;
    import std.exception : assertThrown;
    import std.math : abs, isClose;

    private alias Domain = Model.PhysicsDomain;
    private alias TestParticle = RSPHParticle!Domain;
    static assert(isRSPHParticle!TestParticle);
    static assert(SPHParticle!Domain.sizeof < TestParticle.sizeof);

    private alias GasModel = ModelWithEOS!(Model.IdealGasEOS);
    static assert(is(GasModel.PhysicsDomain == Domain));
}

unittest {
    Model model;
    auto p = TestParticle(1, 1);
    p.velocity.x = 0.6;
    p.density = 2.5;
    p.specificInternalEnergy = 0.5;

    // gamma = 1.25, proper density = 2, specific enthalpy = 2.
    toConserved!Domain(model, p);
    assert(isClose(lorentzFactor(p.velocity), 1.25));
    assert(isClose(p.pressure, 1.0));
    assert(isClose(p.conserved.momentum.x, 1.5));
    assert(isClose(p.conserved.energy, 2.1));

    auto recovered = TestParticle(1, 1);
    recovered.density = p.density;
    recovered.conserved = p.conserved;
    recoverPrimitives!Domain(model, recovered);
    assert((recovered.velocity - p.velocity).length < 1e-12);
    assert(isClose(recovered.specificInternalEnergy, 0.5, 1e-12));
    assert(isClose(recovered.pressure, 1.0, 1e-12));
    assert(recovered.density == 2.5 && recovered.restMassDensity == 1);
}

unittest {
    // An energy-dependent equation of state exercises the coupled pressure solve.
    GasModel gas;
    auto p = TestParticle(1, 1);
    p.density = 3;
    foreach (speed; [0.0, 0.8, 0.9999]) {
        p.velocity = Domain.Velocity(0, -0.6, 0.8) * speed;
        p.specificInternalEnergy = 2;
        toConserved!Domain(gas, p);
        assert(isClose(p.pressure, 2 / lorentzFactor(p.velocity)));
        auto recovered = TestParticle(1, 1);
        recovered.density = p.density;
        recovered.conserved = p.conserved;
        recoverPrimitives!Domain(gas, recovered);
        assert((recovered.velocity - p.velocity).length < 1e-12);
        assert(isClose(recovered.specificInternalEnergy, 2.0, 1e-10));
        assert(isClose(recovered.pressure, p.pressure, 1e-10));
    }

    // At high gamma, P/N is tiny compared with the conserved energy.
    gas.equationOfState.adiabaticIndex = 2;
    p.velocity = Domain.Velocity(0.6, 0, 0.8) * 0.99999999;
    p.density = lorentzFactor(p.velocity);
    p.specificInternalEnergy = 1000;
    toConserved!Domain(gas, p);
    p.pressure = 0;
    recoverPrimitives!Domain(gas, p);
    assert(isClose(p.specificInternalEnergy, 1000.0, 1e-5));
    assert(p.velocity.lengthSquared < 1);
}

unittest {
    Model model;
    auto a = TestParticle(2, 1);
    auto b = TestParticle(3, 1);
    a.position.x = -0.25;
    b.position.x = 0.25;
    a.velocity.x = 0.2;
    b.velocity.x = -0.3;
    a.density = 2;
    b.density = 4;
    a.pressure = 1;
    b.pressure = 2;

    addInteraction!Domain(model, a, b);
    addInteraction!Domain(model, b, a);
    auto gradient = model.kernel.gradient(a.position - b.position, model.h);
    assert(isClose(a.rates.momentum.x, -3 * (0.25 + 0.125) * gradient.x));
    assert(isClose(a.rates.energy, -3 * (0.25 * b.velocity.x + 0.125 * a.velocity.x) * gradient.x));
    assert((a.rates.momentum * a.restMass + b.rates.momentum * b.restMass).length < 1e-12);
    assert(abs(a.rates.energy * a.restMass + b.rates.energy * b.restMass) < 1e-12);

    auto first = a.rates;
    addInteraction!Domain(model, a, b);
    assert(a.rates.momentum == first.momentum * 2);
    assert(a.rates.energy == first.energy * 2);
}

unittest {
    // Viscous work transfers kinetic energy to heat without changing the pair totals.
    GasModel gas;
    gas.dynamicViscosity = 0.05;
    auto a = TestParticle(2, 1);
    auto b = TestParticle(3, 1);
    a.density = 2;
    b.density = 4;
    a.position.x = -0.25;
    b.position.x = 0.25;
    a.velocity.x = 0.6;
    b.velocity.x = -0.2;
    addInteraction!Domain(gas, a, b);
    addInteraction!Domain(gas, b, a);
    assert(a.rates.momentum.x < 0 && b.rates.momentum.x > 0);
    assert((a.rates.momentum * a.restMass + b.rates.momentum * b.restMass).length < 1e-12);
    assert(abs(a.rates.energy * a.restMass + b.rates.energy * b.restMass) < 1e-12);
    assert(isClose(a.rates.energy, 0.2 * a.rates.momentum.x));
    assert(a.rates.energy > a.velocity.dot(a.rates.momentum));
    assert(b.rates.energy > b.velocity.dot(b.rates.momentum));

    // A rigid rotation has no relative motion along the line of centres.
    a.rates = TestParticle.Rates.init;
    a.velocity = Domain.Velocity(0, 0.5, 0);
    b.velocity = -a.velocity;
    addInteraction!Domain(gas, a, b);
    assert(a.rates == TestParticle.Rates.init);
    b.position = a.position;
    addInteraction!Domain(gas, a, b);
    assert(a.rates == TestParticle.Rates.init);
}

unittest {
    // One explicit step. All rates must be computed before moving any particle.
    GasModel gas;
    auto particles = [TestParticle(2, 1), TestParticle(3, 1)];
    particles[0].position.x = -0.25;
    particles[1].position.x = 0.25;
    particles[0].velocity.x = 0.2;
    particles[1].velocity.x = -0.1;
    foreach (ref p; particles) {
        p.specificInternalEnergy = 1;
        foreach (ref other; particles) updateDensity!Domain(gas, p, other);
        toConserved!Domain(gas, p);
    }
    foreach (i, ref p; particles) {
        p.rates = TestParticle.Rates.init;
        addInteraction!Domain(gas, p, particles[1 - i]);
    }

    enum dt = 0.001;
    foreach (ref p; particles) {
        p.conserved.momentum += p.rates.momentum * dt;
        p.conserved.energy += p.rates.energy * dt;
        p.position += p.velocity * dt;
    }
    foreach (ref p; particles) {
        p.density = 0;
        foreach (ref other; particles) updateDensity!Domain(gas, p, other);
        auto expected = p.conserved;
        recoverPrimitives!Domain(gas, p);
        toConserved!Domain(gas, p);
        assert((p.conserved.momentum - expected.momentum).length < 1e-12);
        assert(isClose(p.conserved.energy, expected.energy, 1e-12));
    }
    assert(particles[0].velocity.x < 0.2 && particles[1].velocity.x > -0.1);
}

unittest {
    Model model;
    auto p = TestParticle(1, 1);
    assertThrown!Exception(toConserved!Domain(model, p));
    updateDensity!Domain(model, p, p);
    p.velocity.x = 1;
    assertThrown!Exception(toConserved!Domain(model, p));
    p.velocity.x = 0.25;
    toConserved!Domain(model, p);
    p.conserved.energy = 0;
    auto before = p;
    assertThrown!Exception(recoverPrimitives!Domain(model, p));
    assert(p == before);

    GasModel gas;
    gas.equationOfState.adiabaticIndex = 3;
    assertThrown!Exception(toConserved!Domain(gas, p));
    assert(p == before);
}
