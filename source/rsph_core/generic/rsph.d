/**
 * Special-relativistic SPH in flat spacetime, c = 1, fixed h.
 * See Rosswog, https://arxiv.org/abs/0907.4890, equations (18), (20), (23), (26), (51)-(54).
 *
 * updateDensity sums the computing-frame density Nᵢ = Σⱼ mⱼ W(xᵢ - xⱼ, h), including self once.
 * Initialize with toConserved. Reset particle.rates before each neighbour pass.
 * Integrate particle.conserved and dx/dt = v after accumulating all interactions,
 * then recompute N at the new positions before calling recoverPrimitives.
 * The EOS receives proper density ρ = N / γ and reference density ρ₀ = restMassDensity.
 */
module rsph_core.generic.rsph;

public import rsph_core.generic.sph : updateDensity;
import rsph_core.traits.model : isSPHModel;
import rsph_core.traits.particle : isRSPHParticle;
import std.exception : enforce;
import std.math : abs, isFinite, sqrt;

/// Lorentz factor γ = 1 / sqrt(1 - v · v), with |v| < 1.
auto lorentzFactor(V)(const V velocity) {
    auto speedSquared = velocity.lengthSquared;
    enforce(speedSquared >= 0 && speedSquared < 1, "RSPH requires a subluminal velocity");
    return 1 / sqrt(1 - speedSquared);
}

/// Initialize pressure, canonical momentum S and total energy e per unit rest mass.
/// ρ = N / γ, P = EOS(ρ, ρ₀, u), H = 1 + u + P / ρ.
/// S = γ H v, e = γ H - P / N.
void toConserved(D, Particle, Model)(ref const Model model, ref Particle particle)
    if (isRSPHParticle!Particle && isSPHModel!Model)
{
    auto density = particle.density;
    auto u = particle.specificInternalEnergy;
    enforce(density > 0 && isFinite(density), "RSPH requires a finite, positive density");
    enforce(u >= 0 && isFinite(u), "RSPH requires finite, nonnegative internal energy");

    auto gamma = lorentzFactor(particle.velocity);
    auto rho = density / gamma;
    auto pressure = model.equationOfState.pressure(rho, particle.restMassDensity, u);
    auto enthalpy = 1 + u + pressure / rho;
    auto momentum = particle.velocity * (gamma * enthalpy);
    auto energy = gamma * enthalpy - pressure / density;
    enforce(enthalpy > 0 && isFinite(energy) && energy > momentum.length, "Invalid relativistic fluid state");

    particle.pressure = pressure;
    particle.conserved.momentum = momentum;
    particle.conserved.energy = energy;
}

/// Accumulate the contribution of neighbour j to particle i. Aᵢ = Pᵢ / Nᵢ².
/// dSᵢ/dt += -mⱼ (Aᵢ + Aⱼ) ∇ᵢ Wᵢⱼ.
/// deᵢ/dt += -mⱼ (Aᵢ vⱼ + Aⱼ vᵢ) · ∇ᵢ Wᵢⱼ.
///
/// Optional effective viscosity in the computing frame. For r = xᵢ - xⱼ and v = vᵢ - vⱼ,
/// Fᵢⱼ = 10 μ mⱼ (v · r) ∇ᵢ Wᵢⱼ / (Nᵢ Nⱼ (r² + 0.01 h²)).
/// dSᵢ/dt += Fᵢⱼ, deᵢ/dt += (vᵢ + vⱼ) · Fᵢⱼ / 2.
/// The radial projection uses 2(d + 2) in 3D (Price, https://arxiv.org/abs/1012.1885, eq. 97).
void addInteraction(D, Particle, Model)(ref const Model model, ref Particle particle, ref const Particle neighbour)
    if (isRSPHParticle!Particle && isSPHModel!Model)
{
    enforce(particle.density > 0 && neighbour.density > 0, "RSPH requires positive particle densities");
    auto a = particle.pressure / particle.density / particle.density;
    auto b = neighbour.pressure / neighbour.density / neighbour.density;
    auto offset = particle.position - neighbour.position;
    auto gradient = model.kernel.gradient(offset, model.h);
    particle.rates.momentum = particle.rates.momentum - gradient * (neighbour.restMass * (a + b));
    particle.rates.energy -= neighbour.restMass * (neighbour.velocity * a + particle.velocity * b).dot(gradient);

    static if (is(typeof(model.dynamicViscosity))) {
        if (model.dynamicViscosity > 0) {
            auto radial = (particle.velocity - neighbour.velocity).dot(offset);
            auto distanceSquared = offset.lengthSquared + 0.01 * model.h * model.h;
            auto scale = 10 * model.dynamicViscosity * neighbour.restMass / (particle.density * neighbour.density);
            auto viscousForce = gradient * (scale * radial / distanceSquared);
            // Equal and opposite pair forces do work at the same mean velocity.
            particle.rates.momentum += viscousForce;
            particle.rates.energy += 0.5 * (particle.velocity + neighbour.velocity).dot(viscousForce);
        }
    }
}

/// Recover v, u and P at the updated density N. The EOS must have a unique physical root.
/// Solve q = EOS(ρ, ρ₀, u) / N, starting from the previous pressure divided by N.
/// H = sqrt((e + q)² - |S|²), γ = (e + q) / H, ρ = N / γ.
/// v = S / (e + q), u = H - 1 - γ q, P = N q.
void recoverPrimitives(D, Particle, Model)(ref const Model model, ref Particle particle)
    if (isRSPHParticle!Particle && isSPHModel!Model)
{
    alias Scalar = D.SpecificInternalEnergy;
    auto density = particle.density;
    auto energy = particle.conserved.energy;
    auto momentum = particle.conserved.momentum.length;
    enforce(density > 0 && isFinite(density), "RSPH requires a finite, positive density");
    enforce(isFinite(energy) && energy > momentum, "RSPH requires energy greater than momentum magnitude");

    auto gap = energy - momentum;
    auto q = particle.pressure / density;
    if (!isFinite(q) || gap + q <= 0) q = 0;
    enum tolerance = 32 * Scalar.epsilon;
    Scalar previousQ = 0;
    Scalar previousError = 0;
    foreach (iteration; 0 .. 64) {
        // H^2 = (e + q)^2 - |S|^2. Subtract |S| before adding a small q at high gamma.
        enforce(gap + q > 0, "RSPH pressure implies a superluminal velocity");
        auto enthalpy = sqrt((gap + q) * (energy + momentum + q));
        auto gamma = (energy + q) / enthalpy;
        auto rho = density / gamma;
        auto u = enthalpy - 1 - q * gamma;
        // A trial can fall below zero even when the solution is physical.
        auto thermalEnergy = u < 0 ? 0 : u;
        auto pressure = model.equationOfState.pressure(rho, particle.restMassDensity, thermalEnergy);
        auto next = pressure / density;
        auto error = q - next;
        enforce(isFinite(error) && isFinite(u), "Nonfinite RSPH pressure iteration");

        if (abs(error) * gamma <= tolerance * enthalpy) {
            enforce(u >= -tolerance * gamma * energy, "Negative RSPH internal energy");
            auto velocity = particle.conserved.momentum / (energy + q);
            enforce(velocity.lengthSquared < 1, "RSPH velocity outside representable range");
            particle.velocity = velocity;
            particle.specificInternalEnergy = thermalEnergy;
            particle.pressure = pressure;
            return;
        }

        // Accelerate the EOS iteration with a secant step inside the subluminal domain.
        if (iteration && error != previousError) {
            auto candidate = q - error * (q - previousQ) / (error - previousError);
            if (isFinite(candidate) && gap + candidate > 0) next = candidate;
        }
        previousQ = q;
        previousError = error;
        q = next;
    }
    throw new Exception("RSPH pressure iteration did not converge");
}
