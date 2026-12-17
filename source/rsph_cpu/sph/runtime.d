module rsph_cpu.sph.runtime;

import rsph_core.traits.particle : isSphParticle;
import rsph_cpu.device : CPU;
import rsph_cpu.sph.scene : Scene, SceneBuilder;

class Runtime(Model, P, Storage) {
    alias Particle = P;
    alias ParticleStorage = Storage;
    static assert(isSphParticle!Particle);
    static assert(is(Particle.PhysicsDomain == Model.PhysicsDomain));

    const CPU device;
    const Model model;

    Scene!Runtime[] scenes;

    this(Model model, CPU device) {
        this.device = device;
        this.model = model;
    }

    SceneBuilder!Runtime newBuilder() { return SceneBuilder!Runtime(this); }
    Runtime registerScene(Scene!Runtime scene) { scenes ~= scene; return this; }
}
