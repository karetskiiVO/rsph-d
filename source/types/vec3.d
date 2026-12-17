/**
 * Double-precision vector math for three-dimensional simulations.
 *
 * Vec3 selects SIMDVec3 when the compilation target provides core.simd.double4.
 * Otherwise it uses ScalarVec3. Use the same target flags across modules that
 * exchange vectors, since the two representations have different layouts.
 *
 * With DMD on x86-64, use `dub build -b avx` and `dub test -b unittest-avx`
 * on a CPU with AVX support.
 *
 * ---
 * import types.vec3 : Vec3;
 * auto velocity = Vec3(3, 4, 0);
 * assert(velocity.length == 5);
 * auto direction = velocity.normalized;
 * ---
 */
module types.vec3;

static import core.simd;
import std.math : sqrt;

/// Three doubles, with no padding or SIMD requirement.
alias ScalarVec3 = Vector3!false;

static if (is(core.simd.double4)) {
    /// The fourth lane is padding and never contributes to a scalar result.
    alias SIMDVec3 = Vector3!true;
    alias Vec3 = SIMDVec3;
} else {
    alias Vec3 = ScalarVec3;
}

private struct Vector3(bool simd) {
    static if (simd)
        private core.simd.double4 data = 0.0;
    else
        private double[3] data = 0.0;

    @safe pure nothrow @nogc:

    this(double x, double y, double z) {
        data[0] = x;
        data[1] = y;
        data[2] = z;
    }

    @property ref inout(double) x() inout return { return data[0]; }
    @property ref inout(double) y() inout return { return data[1]; }
    @property ref inout(double) z() inout return { return data[2]; }

    bool opEquals(const Vector3 rhs) const {
        return x == rhs.x && y == rhs.y && z == rhs.z;
    }

    size_t toHash() const {
        return hashOf(z, hashOf(y, hashOf(x)));
    }

    Vector3 opUnary(string op)() const if (op == "-") {
        return this * -1.0;
    }

    Vector3 opBinary(string op)(const Vector3 rhs) const if (op == "+" || op == "-") {
        Vector3 result;
        static if (simd)
            result.data = mixin("data " ~ op ~ " rhs.data");
        else
            static foreach (i; 0 .. 3) {
                result.data[i] = mixin("data[i] " ~ op ~ " rhs.data[i]");
            }
        return result;
    }

    Vector3 opBinary(string op)(double scalar) const if (op == "*" || op == "/") {
        Vector3 result;
        static if (simd) {
            core.simd.double4 factors = scalar;
            factors[3] = 1.0;
            result.data = mixin("data " ~ op ~ " factors");
        } else {
            static foreach (i; 0 .. 3) {
                result.data[i] = mixin("data[i] " ~ op ~ " scalar");
            }
        }
        return result;
    }

    Vector3 opBinaryRight(string op)(double scalar) const if (op == "*") {
        return this * scalar;
    }

    ref Vector3 opOpAssign(string op, T)(T rhs) return
        if (__traits(compiles, this.opBinary!op(rhs)))
    {
        this = this.opBinary!op(rhs);
        return this;
    }

    double dot(const Vector3 rhs) const {
        static if (simd) {
            const products = data * rhs.data;
            return products[0] + products[1] + products[2];
        } else {
            return x * rhs.x + y * rhs.y + z * rhs.z;
        }
    }

    Vector3 cross(const Vector3 rhs) const {
        return Vector3(
            y * rhs.z - z * rhs.y,
            z * rhs.x - x * rhs.z,
            x * rhs.y - y * rhs.x
        );
    }

    @property double lengthSquared() const { return dot(this); }
    @property double length() const { return sqrt(lengthSquared()); }

    /// The zero vector has no direction and stays zero.
    @property Vector3 normalized() const {
        const magnitude = length;
        return magnitude == 0 ? Vector3.init : this / magnitude;
    }
}

@safe pure nothrow @nogc unittest {
    static assert(ScalarVec3.sizeof == 3 * double.sizeof);
    checkVector!ScalarVec3();

    static if (is(core.simd.double4)) {
        static assert(is(Vec3 == SIMDVec3));
        static assert(SIMDVec3.sizeof == core.simd.double4.sizeof);
        checkVector!SIMDVec3();
    } else {
        static assert(is(Vec3 == ScalarVec3));
    }
}

version (unittest)
private void checkVector(V)() @safe pure nothrow @nogc {
    V zero;
    assert(zero.x == 0 && zero.y == 0 && zero.z == 0);
    assert(zero.normalized == zero);
    assert(zero == -zero);
    assert(zero.toHash() == (-zero).toHash());

    const a = V(1, 2, 3);
    const b = V(4, -5, 6);
    assert(a + b == V(5, -3, 9));
    assert(a - b == V(-3, 7, -3));
    assert(-a == V(-1, -2, -3));
    assert(a * 2 == V(2, 4, 6));
    assert(2.0 * a == a * 2);
    assert(a / 2 == V(0.5, 1, 1.5));

    V v = a;
    v.x += 1;
    v.y = 0;
    v.z *= -1;
    assert(v == V(2, 0, -3));
    v = a;
    v += b;
    v -= a;
    v *= -2;
    v /= 4;
    assert(v == V(-2, 2.5, -3));
    assert(a.dot(b) == 12);
    assert(a.cross(b) == V(27, 6, -13));
    assert(b.cross(a) == -a.cross(b));
    assert(a.cross(b).dot(a) == 0);

    const d = V(3, 4, 0);
    assert(d.lengthSquared == 25);
    assert(d.length == 5);
    assert(d.normalized == V(0.6, 0.8, 0));
}
