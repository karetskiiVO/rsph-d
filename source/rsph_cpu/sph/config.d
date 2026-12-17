module rsph_cpu.sph.config;

import rsph.config;
import rsph_cpu.device : CPU;
import rsph_cpu.sph.runtime;

// TODO: make Model sphModel
/// Each scene starts with ParticleStorage.init and appends particles with ~=.
auto build(Particle, ParticleStorage, Model)(Config!(CPU, Model) config) {
    return new Runtime!(Model, Particle, ParticleStorage)(config.model, config.device);
}
