import model;
import particle : SPHParticle;
import rsph.config;
import rsph_core.generic.integrator : SemiImplicitEuler;
import rsph_cpu.sph.config;
import rsph_cpu.device;
import std.algorithm.iteration : map;
import std.algorithm.setops : cartesianProduct;
import std.math : isFinite, sqrt;
import std.range : iota;
import types.vec3 : Vec3;

void main() {
	auto device = new CPU();
	auto model = Model();

	alias Particle = SPHParticle!(Model.PhysicsDomain);
	alias ParticleStorage = Particle[];
	auto runtime = Config!(CPU, Model)(device, model)
		.build!(Particle, ParticleStorage)();

	auto attractionPoint = Model.PhysicsDomain.Position(0, 0, 0);
	auto attraction = delegate(ref const Particle p) {
		enum strength = 9.81;
		enum softeningLength = 0.5;

		auto offset = attractionPoint - p.position;
		auto r2 = offset.lengthSquared + softeningLength * softeningLength;
		return offset * (strength / (r2 * sqrt(r2)));
	};

	auto vortex = delegate(ref const Particle p) {
		enum coreRadius = 1.0;
		enum coreAngularSpeed = 4.0;
		enum spinUpTime = 0.25;

		auto radial = Vec3(p.position.x, 0, p.position.z);
		auto velocity = Vec3(p.velocity.x, 0, p.velocity.z);
		auto angularSpeed = coreAngularSpeed / (1 + radial.lengthSquared / (coreRadius * coreRadius));
		auto omega = Vec3(0, angularSpeed, 0);

		// Turn the horizontal velocity and relax it toward the local tangential speed.
		auto targetVelocity = omega.cross(radial);
		return omega.cross(velocity) + (targetVelocity - velocity) / spinUpTime;
	};

	enum particlesPerEdge = 10;
	enum spacing = 0.5;
	static assert(spacing > 0 && isFinite(spacing), "Particle spacing must be finite and positive");

	enum center = (particlesPerEdge - 1.0) * 0.5;
	auto axis = iota(particlesPerEdge).map!(i => (i - center) * spacing);
	auto particles = cartesianProduct(axis, axis, axis).map!((xyz) {
		auto p = Particle(1.0, 1.0);
		p.position = Model.PhysicsDomain.Position(xyz.expand);
		return p;
	});

	// TODO: collisions
	auto scene = runtime.newBuilder()
		.withIntegrator(SemiImplicitEuler())
		.addForceField(attraction)
		.addForceField(vortex)
		.addParticles(particles)
		.build();

	scene.step(0.01);
}
