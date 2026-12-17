module rsph_cpu.sph.scene;

struct SceneBuilder(Runtime) {
    private Runtime runtime;

    this(Runtime runtime) {
        this.runtime = runtime;
    }

    Scene!Runtime build() { return new Scene!Runtime(runtime); }
}

class Scene(Runtime) {
    alias Particle = Runtime.Particle;
    alias ParticleStorage = Runtime.ParticleStorage;

    private Runtime runtime;
    ParticleStorage particles;

    private this(Runtime runtime) {
        this.runtime = runtime;
    }

    void addParticle(Particle particle) {
        particles ~= particle;
    }
}
