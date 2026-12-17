module rsph_cpu.sph.runtime;

import rsph_core.traits.particle : isSPHParticle;
import rsph_cpu.device : CPU;
import rsph_cpu.sph.scene : SceneBuilder;

class Runtime(Model, P, Storage) {
    alias Particle = P;
    alias ParticleStorage = Storage;
    static assert(isSPHParticle!Particle);
    static assert(is(Particle.PhysicsDomain == Model.PhysicsDomain));

    const CPU device;
    const Model model;

    // TODO: Support storing scenes with different integrator types.
    // Scene!Runtime[] scenes;
    // Runtime registerScene(Scene!Runtime scene) { scenes ~= scene; return this; }

    this(Model model, CPU device) {
        this.device = device;
        this.model = model;
    }

    SceneBuilder!Runtime newBuilder() { return SceneBuilder!Runtime(this); }
}
