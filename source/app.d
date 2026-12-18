import model;
import particle : RSPHParticle;
import rsph.config;
import rsph_core.generic.integrator : RelativisticMidpoint;
import rsph_core.generic.sph : TimeStepConfig;
import rsph_cpu.sph.config;
import rsph_cpu.device;
import std.algorithm.iteration : map;
import std.algorithm.setops : cartesianProduct;
import std.math : isFinite, sqrt;
import std.range : iota;

enum timeStepConfig = TimeStepConfig!(double, double)(maxDt: 0.08, cfl: 0.04);
enum defaultParticlesPerEdge = 100;

auto createScene(int particlesPerEdge = defaultParticlesPerEdge) {
	auto device = new CPU();
	alias GasModel = ModelWithEOS!IdealGasEOS;
	auto model = GasModel();
	model.dynamicViscosity = 0.05;

	alias Particle = RSPHParticle!(GasModel.PhysicsDomain);
	alias ParticleStorage = Particle[];
	auto runtime = Config!(CPU, GasModel)(device, model)
		.build!(Particle, ParticleStorage)();

	enum spacing = 0.5;
	enum restDensity = 1.0;
	enum mass = restDensity * spacing ^^ 3;
	static assert(spacing > 0 && isFinite(spacing), "Particle spacing must be finite and positive");

	auto center = (particlesPerEdge - 1.0) * 0.5;
	auto halfExtent = center * spacing;
	auto attractionPoint = GasModel.PhysicsDomain.Position(halfExtent + 2 * spacing, 0.4 * halfExtent, -0.25 * halfExtent);
	// Keep the potential depth fixed across resolutions, in units with c = 1.
	auto softeningLength = particlesPerEdge * spacing * 0.2;
	auto strength = 2 * softeningLength;
	auto attraction = delegate(ref const Particle p) {
		auto offset = attractionPoint - p.position;
		auto r2 = offset.lengthSquared + softeningLength * softeningLength;
		return offset * (strength / (r2 * sqrt(r2)));
	};

	auto axis = iota(particlesPerEdge).map!(i => (i - center) * spacing);
	auto particles = cartesianProduct(axis, axis, axis).map!((xyz) {
		auto p = Particle(mass, restDensity);
		p.position = GasModel.PhysicsDomain.Position(xyz.expand);
		p.specificInternalEnergy = 0.1;
		return p;
	});

	// TODO: collisions
	return runtime.newBuilder()
		.withIntegrator(RelativisticMidpoint())
		.addForceField(attraction)
		.addParticles(particles)
		.build();
}

version (UnityDemo) {
	// Unity calls createScene through the native plugin.
} else {
	void main() {
		auto scene = createScene();
		scene.stepAdaptive(timeStepConfig);
	}
}
