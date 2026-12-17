module rsph_cpu.sph.config;

import rsph.config;
import rsph_core.traits.model : isSPHModel;
import rsph_cpu.device : CPU;
import rsph_cpu.sph.runtime;

auto build(Particle, ParticleStorage, Model)(Config!(CPU, Model) config)
    if (isSPHModel!Model)
{
    return new Runtime!(Model, Particle, ParticleStorage)(config.model, config.device);
}
