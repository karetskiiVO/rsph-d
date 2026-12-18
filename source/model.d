module model;

import rsph_core.traits.model : isSPHModel;
import std.math : PI, sqrt;
import types.vec3 : Vec3;

/// Both equations of state use the same particle and kernel units.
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

/// Linear pressure law for an isothermal fluid. P = k (ρ - ρ₀).
struct LinearEOS {
	double stiffness = 1.0; /// Pressure change per unit density.

	@property double soundSpeed() const { return sqrt(stiffness); }

	double pressure(double density, double restDensity, double /* specificInternalEnergy */) const {
		return stiffness * (density - restDensity);
	}
}

/// Ideal gas pressure P = (Γ - 1) ρ u, with Γ = 4/3 by default.
struct IdealGasEOS {
	double adiabaticIndex = 4.0 / 3;

	/// Upper bound for the sound speed in the fluid frame, in units of c.
	@property double soundSpeed() const { return sqrt(adiabaticIndex - 1); }

	double pressure(double density, double /* restDensity */, double specificInternalEnergy) const {
		import std.exception : enforce;

		enforce(adiabaticIndex > 1 && adiabaticIndex <= 2, "RSPH requires 1 < adiabatic index <= 2");
		return (adiabaticIndex - 1) * density * specificInternalEnergy;
	}
}

/// Default model for the Newtonian scene.
alias Model = ModelWithEOS!LinearEOS;

/// Select the pressure law at compile time, e.g. ModelWithEOS!IdealGasEOS.
struct ModelWithEOS(EOS) {
	alias PhysicsDomain = .PhysicsDomain;
	alias LinearEOS = .LinearEOS;
	alias IdealGasEOS = .IdealGasEOS;
	alias EquationOfState = EOS;

	/// Three-dimensional SPH kernels with support radius h.
	struct Kernel {
		// Keep arithmetic in double on both the main thread and task-pool workers.
		private enum double poly6Factor = 315.0 / (64 * PI);
		private enum double gradientAndViscosityFactor = 45.0 / PI;

		/// Poly6 density weight.
		double value(const Vec3 offset, double h) const {
			auto q = 1 - offset.lengthSquared / (h * h);
			if (q <= 0) return 0;
			return poly6Factor * q * q * q / (h * h * h);
		}

		/// Spiky pressure gradient. Coincident particles have no preferred direction.
		Vec3 gradient(const Vec3 offset, double h) const {
			auto r = offset.length;
			if (r == 0 || r >= h) return Vec3.init;
			auto q = 1 - r / h;
			return offset * (-gradientAndViscosityFactor * q * q / (r * h * h * h * h));
		}

		/// Nonnegative Laplacian for the velocity diffusion term.
		double viscosityLaplacian(const Vec3 offset, double h) const {
			auto r = offset.length;
			if (r >= h) return 0;
			return gradientAndViscosityFactor * (1 - r / h) / (h * h * h * h * h);
		}
	}

	Kernel kernel;                    /// Spatial smoothing functions.
	EquationOfState equationOfState;  /// Fluid pressure law.
	double dynamicViscosity = 0;      /// Zero disables viscosity.
	private PhysicsDomain.Length smoothingLength = 1.0;

	this(PhysicsDomain.Length h) {
		assert(h > 0);
		smoothingLength = h;
	}

	@property PhysicsDomain.Length h() const { return smoothingLength; }
}

static assert(isSPHModel!Model);
static assert(isSPHModel!(ModelWithEOS!IdealGasEOS));
