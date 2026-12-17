module rsph_cpu.sph.scene;

import std.algorithm.mutation : swap;

private void eachNeighbour(Storage, Particle, Length, F)(ref Storage particles, ref const Particle center, Length h, scope F visit) {
    assert(0, "unimplemented");
}

struct SceneBuilder(Runtime) {
    private Runtime runtime;
    private Runtime.ParticleStorage particles;

    this(Runtime runtime) {
        this.runtime = runtime;
    }

    ref SceneBuilder addParticle(Runtime.Particle particle) return {
        particles ~= particle;
        return this;
    }

    auto withIntegrator(Integrator)(Integrator integrator) {
        auto builder = SceneBuilderWithIntegrator!(Runtime, Integrator)(SceneBuilder(runtime), integrator);
        swap(particles, builder.base.particles);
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

    // TODO: Panic if build wasnt invoked
    Scene!(Runtime, Integrator) build() {
        auto scene = new Scene!(Runtime, Integrator)(base.runtime, integrator);
        swap(base.particles, scene.particles);

        // base.runtime.registerScene(scene);
        return scene;
    }
}

class Scene(Runtime, Integrator) {
    alias Particle = Runtime.Particle;
    alias ParticleStorage = Runtime.ParticleStorage;

    private Runtime runtime;
    private Integrator integrator;
    ParticleStorage particles;

    private this(Runtime runtime, Integrator integrator) {
        this.runtime = runtime;
        this.integrator = integrator;
    }

    void step()(Particle.PhysicsDomain.Time dt) {
        import sph = rsph_core.generic.sph;
        import std.exception : enforce;
        import std.math : isFinite;
        import std.traits : isFloatingPoint;

        alias D = Particle.PhysicsDomain;
        enforce(dt > 0 && isFinite(dt), "SPH requires a finite, positive time step");
        enforce(runtime.model.h > 0 && isFinite(runtime.model.h), "SPH requires a finite, positive smoothing length");

        // TODO: I'm not really sure
        enum hasViscosity = is(typeof(runtime.model.dynamicViscosity));
        static if (hasViscosity) {
            auto mu = runtime.model.dynamicViscosity;
            enforce(mu >= 0 && isFinite(mu), "SPH requires finite, nonnegative dynamic viscosity");
        }

        runtime.device.each(particles, (ref Particle p) {
            p.density = 0;
            sph.updateDensity!D(runtime.model, p, p);
            particles.eachNeighbour(p, runtime.model.h, (ref const Particle neighbour) {
                sph.updateDensity!D(runtime.model, p, neighbour);
            });
            enforce(p.density > 0 && isFinite(p.density), "SPH requires a finite, positive density");
            sph.calcPressure!D(runtime.model, p);
        });

        runtime.device.each(particles, (ref Particle p) {
            static if (isFloatingPoint!(D.Acceleration)) p.acceleration = 0;
            else p.acceleration = D.Acceleration.init;
            particles.eachNeighbour(p, runtime.model.h, (ref const Particle neighbour) {
                sph.calcInternalAcceleration!D(runtime.model, p, neighbour);
                static if (hasViscosity) {
                    if (mu > 0) sph.calcViscosityAcceleration!D(runtime.model, p, neighbour, mu);
                }
            });
        });

        runtime.device.each(particles, (ref Particle p) {
            integrator.integrate(p, dt);
        });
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
