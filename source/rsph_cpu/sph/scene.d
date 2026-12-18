module rsph_cpu.sph.scene;

import rsph_cpu.sph.spatial_hash : SpatialHash;
import rsph_core.generic.sph : TimeStepConfig;
import rsph_core.traits.particle : isRSPHParticle;
import std.algorithm.mutation : swap;
import std.exception : enforce;
import std.range.primitives : isInfinite;
import std.traits : ForeachType;

/// Returns acceleration for SPH or external dS/dt per unit rest mass for RSPH.
/// CPU workers may call the field concurrently.
alias ForceField(Particle) = Particle.PhysicsDomain.Acceleration delegate(ref const Particle particle);
alias ParticleInitializer(Particle) = void delegate(size_t index, ref Particle particle);

struct SceneBuilder(Runtime) {
    private Runtime runtime;
    private Runtime.ParticleStorage particles;
    private ForceField!(Runtime.Particle)[] forceFields;

    this(Runtime runtime) {
        this.runtime = runtime;
    }

    ref SceneBuilder addParticle(Runtime.Particle particle) return {
        particles ~= particle;
        return this;
    }

    /// Appends particles from a finite iterable in a single pass.
    ref SceneBuilder addParticles(R)(auto ref R source) return
        if (!isInfinite!R && is(ForeachType!R : Runtime.Particle))
    {
        foreach (p; source) addParticle(p);
        return this;
    }

    /// Initializes new particles in place, with indices starting at zero for each batch.
    ref SceneBuilder addParticles()(size_t count, scope ParticleInitializer!(Runtime.Particle) initialize) return {
        if (count == 0) return this;
        enforce(initialize !is null, "A particle initializer must be callable");
        auto start = particles.length;
        auto end = start + count;
        enforce(end >= start, "Particle count overflow");

        static if (__traits(compiles, particles.length = end)) {
            particles.length = end;
            scope (failure) particles.length = start;
            foreach (i; 0 .. count) initialize(i, particles[start + i]);
        } else {
            particles.reserve(end);
            scope (failure) particles.shrinkTo(start);
            foreach (i; 0 .. count) {
                particles ~= Runtime.Particle.init;
                initialize(i, particles[][$ - 1]);
            }
        }
        return this;
    }

    ref SceneBuilder addForceField(ForceField!(Runtime.Particle) field) return {
        enforce(field !is null, "A force field must be callable");
        forceFields ~= field;
        return this;
    }

    auto withIntegrator(Integrator)(Integrator integrator) {
        auto builder = SceneBuilderWithIntegrator!(Runtime, Integrator)(SceneBuilder(runtime), integrator);
        swap(this, builder.base);
        return builder;
    }
}

struct SceneBuilderWithIntegrator(Runtime, Integrator) {
    private SceneBuilder!Runtime base;
    private Integrator integrator;

    ref SceneBuilderWithIntegrator addParticle(Runtime.Particle particle) return {
        base.addParticle(particle);
        return this;
    }

    ref SceneBuilderWithIntegrator addParticles(R)(auto ref R source) return
        if (!isInfinite!R && is(ForeachType!R : Runtime.Particle))
    {
        base.addParticles(source);
        return this;
    }

    ref SceneBuilderWithIntegrator addParticles()(size_t count, scope ParticleInitializer!(Runtime.Particle) initialize) return {
        base.addParticles(count, initialize);
        return this;
    }

    ref SceneBuilderWithIntegrator addForceField(ForceField!(Runtime.Particle) field) return {
        base.addForceField(field);
        return this;
    }

    // TODO: Panic if build wasnt invoked
    Scene!(Runtime, Integrator) build() {
        auto scene = new Scene!(Runtime, Integrator)(base.runtime, integrator);
        swap(base.particles, scene.particles);
        swap(base.forceFields, scene.forceFields);

        // base.runtime.registerScene(scene);
        return scene;
    }
}

class Scene(Runtime, Integrator) {
    alias Particle = Runtime.Particle;
    alias ParticleStorage = Runtime.ParticleStorage;
    private alias D = Particle.PhysicsDomain;
    private enum relativistic = isRSPHParticle!Particle;
    private enum hasViscosity = is(typeof(runtime.model.dynamicViscosity));

    private Runtime runtime;
    private Integrator integrator;
    private ForceField!Particle[] forceFields;
    private SpatialHash!Particle neighbours;
    ParticleStorage particles;

    private this(Runtime runtime, Integrator integrator) {
        this.runtime = runtime;
        this.integrator = integrator;
    }

    void step()(D.Time dt) {
        import std.math : isFinite;

        enforce(dt > 0 && isFinite(dt), "SPH requires a finite, positive time step");
        computeRates();
        integrate(dt);
    }

    /// Use the current forces and densities to choose one common step for all particles.
    D.Time stepAdaptive()(TimeStepConfig!(D.Length, D.Time) config) {
        import rsph_core.generic.sph : TimeStepState, calcDt;
        import std.algorithm : max;
        import std.math : isFinite, sqrt;

        computeRates();
        TimeStepState!(D.Length) state;
        state.maxSoundSpeed = runtime.model.equationOfState.soundSpeed;
        D.Length speedSquared = 0;
        D.Length accelerationSquared = 0;
        foreach (ref p; particles[]) {
            auto v2 = p.velocity.lengthSquared;
            static if (relativistic) auto a2 = p.rates.momentum.lengthSquared;
            else auto a2 = p.acceleration.lengthSquared;
            enforce(isFinite(v2) && isFinite(a2), "Nonfinite velocity or acceleration");
            speedSquared = max(speedSquared, v2);
            accelerationSquared = max(accelerationSquared, a2);
            static if (hasViscosity) {
                state.maxKinematicViscosity = max(state.maxKinematicViscosity, runtime.model.dynamicViscosity / p.density);
            }
        }
        state.maxSpeed = sqrt(speedSquared);
        state.maxAcceleration = sqrt(accelerationSquared);
        auto dt = calcDt!D(runtime.model.h, state, config);
        integrate(dt);
        return dt;
    }

    private void computeRates()() {
        static if (hasViscosity) {
            import std.math : isFinite;
            auto mu = runtime.model.dynamicViscosity;
            enforce(mu >= 0 && isFinite(mu), "SPH requires finite, nonnegative dynamic viscosity");
        }
        static if (relativistic) {
            if (!initialized) {
                refreshState(particles[], true);
                initialized = true;
            }
            relativisticRates(particles[]);
        } else {
            computeAccelerations();
        }
    }

    static if (relativistic) {
        private Particle[] midpoint;
        private bool initialized;

        private void refreshState(Particle[] sample, bool initial) {
            import sr = rsph_core.generic.rsph;
            import std.math : isFinite;

            enforce(runtime.model.h > 0 && isFinite(runtime.model.h), "Invalid RSPH smoothing length");
            neighbours.rebuild(sample, runtime.model.h);
            runtime.device.each(sample, (size_t i, ref Particle p) {
                p.density = 0;
                sr.updateDensity!D(runtime.model, p, p);
                neighbours.eachNeighbour(i, (ref const Particle neighbour) {
                    sr.updateDensity!D(runtime.model, p, neighbour);
                });
                if (initial) sr.toConserved!D(runtime.model, p);
                else sr.recoverPrimitives!D(runtime.model, p);
            });
        }

        private void relativisticRates(Particle[] sample) {
            import sr = rsph_core.generic.rsph;

            runtime.device.each(sample, (size_t i, ref Particle p) {
                p.rates = Particle.Rates.init;
                neighbours.eachNeighbour(i, (ref const Particle neighbour) {
                    sr.addInteraction!D(runtime.model, p, neighbour);
                });
                foreach (field; forceFields) {
                    // The external force also does work, de/dt = v · dS/dt.
                    auto force = field(p);
                    p.rates.momentum += force;
                    p.rates.energy += p.velocity.dot(force);
                }
            });
        }
    }

    private void computeAccelerations()() {
        import sph = rsph_core.generic.sph;
        import std.math : isFinite;
        import std.traits : isFloatingPoint;

        enforce(runtime.model.h > 0 && isFinite(runtime.model.h), "SPH requires a finite, positive smoothing length");

        neighbours.rebuild(particles[], runtime.model.h);
        runtime.device.each(particles, (size_t i, ref Particle p) {
            p.density = 0;
            sph.updateDensity!D(runtime.model, p, p);
            neighbours.eachNeighbour(i, (ref const Particle neighbour) {
                sph.updateDensity!D(runtime.model, p, neighbour);
            });
            enforce(p.density > 0 && isFinite(p.density), "SPH requires a finite, positive density");
            sph.calcPressure!D(runtime.model, p);
        });

        runtime.device.each(particles, (size_t i, ref Particle p) {
            static if (isFloatingPoint!(D.Acceleration)) p.acceleration = 0;
            else p.acceleration = D.Acceleration.init;
            neighbours.eachNeighbour(i, (ref const Particle neighbour) {
                sph.calcInternalAcceleration!D(runtime.model, p, neighbour);
                static if (hasViscosity) {
                    auto mu = runtime.model.dynamicViscosity;
                    if (mu > 0) sph.calcViscosityAcceleration!D(runtime.model, p, neighbour, mu);
                }
            });

            if (forceFields.length) {
                // Every field sees the same particle state before external acceleration.
                auto acceleration = p.acceleration;
                foreach (field; forceFields) acceleration = acceleration + field(p);
                p.acceleration = acceleration;
            }
        });
    }

    private void integrate()(D.Time dt) {
        static if (relativistic) {
            midpoint.length = particles.length;
            runtime.device.each(particles, (size_t i, ref Particle p) {
                midpoint[i] = p;
                integrator.integrate(midpoint[i], p, dt * 0.5);
            });
            refreshState(midpoint, false);
            relativisticRates(midpoint);
            runtime.device.each(particles, (size_t i, ref Particle p) {
                integrator.integrate(p, midpoint[i], dt);
            });
            refreshState(particles[], false);
        } else {
            runtime.device.each(particles, (ref Particle p) {
                integrator.integrate(p, dt);
            });
        }
    }
}

version (unittest) {
    import model : Model;
    import particle : SPHParticle;
    import rsph_core.generic.integrator : SemiImplicitEuler;
    import rsph_cpu.device : CPU;
    import std.math : isClose;

    private alias TestParticle = SPHParticle!(Model.PhysicsDomain);

    private auto testBuilder(Storage = TestParticle[])(Model model = Model.init, CPU.Settings settings = CPU.Settings.init) {
        import rsph.config : Config;
        import rsph_cpu.sph.config : build;

        auto runtime = Config!(CPU, Model)(new CPU(settings), model).build!(TestParticle, Storage)();
        return runtime.newBuilder().withIntegrator(SemiImplicitEuler());
    }
}

unittest {
    import model : ModelWithEOS, IdealGasEOS;
    import particle : RSPHParticle;
    import rsph.config : Config;
    import rsph_core.generic.integrator : RelativisticMidpoint;
    import rsph_cpu.sph.config : build;

    alias Gas = ModelWithEOS!IdealGasEOS;
    alias P = RSPHParticle!(Gas.PhysicsDomain);
    auto runtime = Config!(CPU, Gas)(new CPU(), Gas()).build!(P, P[])();
    auto builder = runtime.newBuilder().withIntegrator(RelativisticMidpoint());
    auto a = P(0.125, 1);
    a.position.x = -0.25;
    a.specificInternalEnergy = 0.1;
    auto b = a;
    b.position.x = 0.25;
    auto pair = builder.addParticle(a).addParticle(b).build();
    pair.step(0.01);
    assert(pair.particles[0].velocity.x < 0);
    assert(pair.particles[0].velocity == -pair.particles[1].velocity);
    assert(isClose(pair.particles[0].conserved.energy + pair.particles[1].conserved.energy, 2.2));

    // A constant force gives S(t) = F t. The field must also supply energy.
    auto scene = runtime.newBuilder().withIntegrator(RelativisticMidpoint())
        .addForceField(p => Gas.PhysicsDomain.Acceleration(1, 0, 0)).addParticle(a).build();
    auto config = TimeStepConfig!(double, double)(maxDt: 0.08, cfl: 0.04);
    double elapsed = 0;
    foreach (_; 0 .. 64) elapsed += scene.stepAdaptive(config);
    ref p = scene.particles[0];
    assert(isClose(p.conserved.momentum.x, elapsed, 1e-12));
    assert(p.conserved.energy > 1.1 && p.specificInternalEnergy >= 0);
    assert(p.velocity.x > 0.5 && p.velocity.lengthSquared < 1);

    auto viscousPair(double mu) {
        Gas gas;
        gas.dynamicViscosity = mu;
        auto rt = Config!(CPU, Gas)(new CPU(), gas).build!(P, P[])();
        return rt.newBuilder().withIntegrator(RelativisticMidpoint()).addParticle(a).addParticle(b).build();
    }

    a.velocity.x = 0.4;
    b.velocity.x = -0.4;
    auto ideal = viscousPair(0);
    auto viscous = viscousPair(0.05);
    ideal.step(0.01);
    viscous.step(0.01);
    assert(viscous.particles[0].velocity.x < ideal.particles[0].velocity.x);
    assert(viscous.particles[0].specificInternalEnergy > ideal.particles[0].specificInternalEnergy);
    assert(isClose(viscous.particles[0].conserved.energy, ideal.particles[0].conserved.energy));

    import std.exception : assertThrown;
    assertThrown!Exception(viscousPair(-1).step(0.01));
    assertThrown!Exception(viscousPair(double.nan).stepAdaptive(config));
    config.viscosityFactor = 0.001;
    assert(viscousPair(0.05).stepAdaptive(config) < ideal.stepAdaptive(config));
}

unittest {
    import types.vec3 : Vec3;

    Model model;
    model.equationOfState.stiffness = 25;
    auto scene = testBuilder(model)
        .addForceField(p => Vec3(100, 0, 0))
        .addParticle(TestParticle(1, 1))
        .build();
    auto config = TimeStepConfig!(double, double)(maxDt: 1, cfl: 0.2);
    auto dt = scene.stepAdaptive(config);
    assert(isClose(dt, 0.025));
    assert(isClose(scene.particles[0].velocity.x, 100 * dt));
    assert(isClose(scene.particles[0].position.x, 100 * dt * dt));
    config.cfl = 0.05;
    assert(isClose(scene.stepAdaptive(config), 0.05 / (5 + 2.5)));
}

unittest {
    Model model;
    model.dynamicViscosity = 10;
    auto scene = testBuilder(model).addParticle(TestParticle(0.125, 1)).build();
    auto dt = scene.stepAdaptive(TimeStepConfig!(double, double)(maxDt: 1));
    assert(isClose(dt, 0.125 * scene.particles[0].density / model.dynamicViscosity));
}

unittest {
    import std.algorithm : equal, filter, map;
    import std.range : iota;

    auto first = [TestParticle(1, 1)];
    auto rest = iota(2, 7).filter!(i => i % 2 == 0).map!(i => TestParticle(i, 1));
    auto scene = testBuilder()
        .addParticles(first)
        .addParticles(first[0 .. 0])
        .addParticles(rest)
        .build();

    assert(scene.particles.map!(p => p.restMass).equal([1, 2, 4, 6]));
}

unittest {
    auto builder = testBuilder();
    TestParticle* first;
    auto scene = builder.addParticle(TestParticle(1, 1))
        .addParticles(3, (size_t i, ref TestParticle p) {
            if (i == 0) first = &p;
            p.restMass = i + 2;
            p.restMassDensity = 1;
        })
        .build();

    assert(scene.particles.length == 4);
    assert(first is &scene.particles[1]);
    foreach (i, ref p; scene.particles) assert(p.restMass == i + 1);
    builder.addParticles(0, (size_t i, ref TestParticle p) { assert(0); });
    assert(builder.build().particles.length == 0);
}

unittest {
    import rsph.config : Config;
    import rsph_cpu.sph.config : build;
    import types.vec3 : Vec3;

    auto runtime = Config!(CPU, Model)(new CPU(), Model()).build!(TestParticle, TestParticle[])();
    auto gravity = Vec3(0, -4, 0);
    auto builder = runtime.newBuilder()
        .addForceField(p => gravity)
        .withIntegrator(SemiImplicitEuler())
        .addForceField(p => -p.position);

    auto particle = TestParticle(2, 1);
    particle.position.x = 2;
    auto scene = builder.addParticle(particle).build();
    auto other = builder.addParticle(particle).build();

    scene.step(0.5);
    ref p = scene.particles[0];
    assert(p.acceleration == Vec3(-2, -4, 0));
    assert(p.velocity == Vec3(-1, -2, 0));
    assert(p.position == Vec3(1.5, -1, 0));

    scene.step(0.5);
    assert(p.acceleration == Vec3(-1.5, -3, 0));
    other.step(0.5);
    assert(other.particles[0].acceleration == Vec3.init);
}

unittest {
    auto builder = testBuilder(Model(2.0));
    builder.build().step(0.25);
    auto p = TestParticle(8, 1);
    p.velocity.x = 2;
    p.acceleration.x = 10;
    p.density = 42;
    auto scene = builder.addParticle(p).build();

    scene.step(0.25);
    scene.step(0.25);
    ref result = scene.particles[0];
    assert(isClose(result.density, 1.5666814710608448));
    assert(result.acceleration.lengthSquared == 0);
    assert(result.velocity.x == 2);
    assert(result.position.x == 1);
}

unittest {
    auto a = TestParticle(1, 1);
    auto b = TestParticle(1, 1);
    a.position.x = -0.25;
    b.position.x = 0.25;
    auto scene = testBuilder().addParticle(a).addParticle(b).build();

    scene.step(0.01);
    ref left = scene.particles[0];
    ref right = scene.particles[1];
    assert(isClose(left.density, 2.227625216664639));
    assert(isClose(left.pressure, 1.227625216664639));
    assert(isClose(left.acceleration.x, -1.771797951453793));
    assert(isClose(left.velocity.x, -0.017717979514538));
    assert(isClose(left.position.x, -0.2501771797951454));
    assert(left.position == -right.position);
    assert(left.velocity == -right.velocity);
}

unittest {
    import std.exception : assertThrown;

    auto invalid = testBuilder().addParticle(TestParticle(0, 1)).build();
    assertThrown!Exception(invalid.step(0.01));
    auto scene = testBuilder().addParticle(TestParticle(1, 1)).build();
    assertThrown!Exception(scene.step(0));
    assertThrown!Exception(scene.step(double.infinity));
    assert(scene.particles[0].density == 0);
}

unittest {
    Model model;
    model.dynamicViscosity = 1;
    auto builder = testBuilder(model);
    auto p = TestParticle(1, 1);
    p.velocity.x = 1;
    builder.addParticle(p);
    p.velocity.x = -1;
    auto scene = builder.addParticle(p).build();

    scene.step(0.01);
    assert(isClose(scene.particles[0].acceleration.x, -2.917905557619908));
    assert(scene.particles[0].velocity == -scene.particles[1].velocity);
}

unittest {
    import std.array : Appender;

    auto model = Model(0.5);
    model.dynamicViscosity = 0.1;
    auto serialBuilder = testBuilder(model, CPU.Settings(parallel: false));
    auto parallelBuilder = testBuilder!(Appender!(TestParticle[]))(model, CPU.Settings(parallelThreshold: 2, workUnitSize: 1));
    foreach (i; 0 .. 64) {
        auto p = TestParticle(1 + i % 3, 1);
        p.position.x = 0.125 * i;
        p.velocity.y = i % 2;
        serialBuilder.addParticle(p);
        parallelBuilder.addParticle(p);
    }

    auto serial = serialBuilder.build();
    auto parallel = parallelBuilder.build();
    foreach (_; 0 .. 3) {
        serial.step(0.001);
        parallel.step(0.001);
        assert(serial.particles.length == parallel.particles.data.length);
        foreach (i, ref expected; serial.particles) {
            ref actual = parallel.particles.data[i];
            assert(isClose(expected.density, actual.density, 1e-12));
            assert(isClose(expected.pressure, actual.pressure, 1e-12));
            assert((expected.acceleration - actual.acceleration).length < 1e-12);
            assert((expected.velocity - actual.velocity).length < 1e-12);
            assert((expected.position - actual.position).length < 1e-12);
        }
    }
}
