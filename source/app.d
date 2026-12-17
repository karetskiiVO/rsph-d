import model;
import particle : SPHParticle;
import rsph.config;
import rsph_core.generic.integrator : SemiImplicitEuler;
import rsph_cpu.sph.config;
import rsph_cpu.device;

void main() {
	auto device = new CPU();
	auto model = Model();

	alias Particle = SPHParticle!(Model.PhysicsDomain);
	alias ParticleStorage = Particle[];
	auto runtime = Config!(CPU, Model)(device, model)
		.build!(Particle, ParticleStorage)();

	auto left = Particle(1.0, 1.0);
	auto right = Particle(1.0, 1.0);
	left.position.x = -0.25;
	right.position.x = 0.25;

	auto scene = runtime.newBuilder()
		.withIntegrator(SemiImplicitEuler())
		.addParticle(left)
		.addParticle(right)
		.build();

	scene.step(0.01);
}
