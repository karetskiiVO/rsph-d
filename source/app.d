import model;
import particle : SphParticle;
import rsph.config;
import rsph_cpu.sph.config;
import rsph_cpu.device;

void main() {
	auto device = new CPU();
	auto model = Model();

	alias Particle = SphParticle!(Model.PhysicsDomain);
	alias ParticleStorage = Particle[];
	auto runtime = Config!(CPU, Model)(device, model)
		.build!(Particle, ParticleStorage)();

	auto scene = runtime
		.newBuilder()
		.build();
}
