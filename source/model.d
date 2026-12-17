module model;

import rsph_core.traits.model : isModel;
import types.vec3 : Vec3;

struct Model {
	struct PhysicsDomain {
		alias Time = double;
		alias Length = double;
		alias Mass = double;
		alias Force = Vec3;
		alias Position = Vec3;
		alias Displacement = Vec3;
		alias Velocity = Vec3;
		alias Acceleration = Vec3;
		alias Density = double;
		alias Pressure = double;
		alias SpecificInternalEnergy = double;
	}

	private PhysicsDomain.Length smoothingLength = 1.0;

	this(PhysicsDomain.Length h) {
		assert(h > 0);
		smoothingLength = h;
	}

	@property PhysicsDomain.Length h() const { return smoothingLength; }
}

static assert(isModel!Model);
