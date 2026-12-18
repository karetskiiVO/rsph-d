module rsph_cpu.sph.spatial_hash;

/// A read-only view of the neighbours during the density and force passes.
package struct SpatialHash(Particle) {
    private alias Length = Particle.PhysicsDomain.Length;
    private enum end = size_t.max;

    private struct Cell {
        long x, y, z;
    }

    private struct Entry {
        Cell cell;
        size_t next;
    }

    private const(Particle)[] particles;
    private Length radiusSquared;
    private size_t[] heads;
    private Entry[] entries;

    private size_t bucket(Cell cell) const {
        return hashOf(cell) % heads.length;
    }

    /// Reuse the buckets and collision chains without reordering the particles.
    void rebuild(const(Particle)[] particles, Length h) {
        import std.exception : enforce;
        import std.math : floor;

        long coordinate(Length value) {
            auto index = floor(value / h);
            enforce(index > long.min && index < long.max, "Particle outside spatial hash coordinate range");
            return cast(long) index;
        }

        this.particles = particles;
        radiusSquared = h * h;
        heads.length = particles.length;
        heads[] = end;
        entries.length = particles.length;

        // Prepend in reverse order so each cell is traversed in particle order.
        foreach_reverse (i, ref p; particles) {
            auto cell = Cell(coordinate(p.position.x), coordinate(p.position.y), coordinate(p.position.z));
            auto slot = bucket(cell);
            entries[i] = Entry(cell, heads[slot]);
            heads[slot] = i;
        }
    }

    /// Cells have side h, so all candidates are in the surrounding 3 x 3 x 3 block.
    void eachNeighbour(F)(size_t i, scope F visit) const {
        auto home = entries[i].cell;
        foreach (dx; -1 .. 2) {
            foreach (dy; -1 .. 2) {
                foreach (dz; -1 .. 2) {
                    auto cell = Cell(home.x + dx, home.y + dy, home.z + dz);
                    for (size_t j = heads[bucket(cell)]; j != end; j = entries[j].next) {
                        // Different cells can share a bucket.
                        if (j == i || entries[j].cell != cell) continue;
                        auto delta = particles[i].position - particles[j].position;
                        if (delta.lengthSquared <= radiusSquared) visit(particles[j]);
                    }
                }
            }
        }
    }
}

unittest {
    import model : Model;
    import particle : SPHParticle;
    import types.vec3 : Vec3;

    alias Particle = SPHParticle!(Model.PhysicsDomain);
    SpatialHash!Particle grid;
    Particle[] particles;

    void check(double h) {
        grid.rebuild(particles, h);
        auto seen = new bool[particles.length];
        foreach (i, ref p; particles) {
            seen[] = false;
            grid.eachNeighbour(i, (ref const Particle neighbour) {
                auto j = &neighbour - particles.ptr;
                assert(!seen[j]);
                seen[j] = true;
            });
            foreach (j, ref q; particles) {
                auto dx = p.position.x - q.position.x;
                auto dy = p.position.y - q.position.y;
                auto dz = p.position.z - q.position.z;
                auto expected = i != j && dx * dx + dy * dy + dz * dz <= h * h;
                assert(seen[j] == expected);
            }
        }
    }

    check(1);
    particles ~= Particle(1, 1);
    check(1);
    // Coincident particles, exact radius, negative cells and diagonal neighbours.
    foreach (pos; [Vec3.init, Vec3(-1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, 1.001),
                   Vec3(-0.2, -0.2, -0.2), Vec3(0.2, 0.2, 0.2), Vec3(0.9, 0.9, 0.9)]) {
        auto p = Particle(1, 1);
        p.position = pos;
        particles ~= p;
    }
    check(1);
    particles[0].position = Vec3(5, 6, 7);
    check(1);
    check(0.25);
    particles.length = 2;
    check(1);
}
