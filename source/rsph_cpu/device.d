module rsph_cpu.device;

import rsph.device : Device, isDevice;

@Device class CPU {
    struct Settings {
        bool parallel = true;
        size_t parallelThreshold = 1024;
        size_t workUnitSize = 0;
    }

    const Settings settings;

    this(Settings settings = Settings.init) {
        this.settings = settings;
    }

    void each(F)(size_t begin, size_t end, scope F action) const {
        import std.parallelism : parallel, totalCPUs;
        import std.range : iota;

        if (begin >= end) return;
        auto count = end - begin;
        if (
            !settings.parallel ||
            count < settings.parallelThreshold ||
            count == 1 ||
            count <= settings.workUnitSize ||
            totalCPUs < 2
        ) {
            for (size_t i = begin; i < end; ++i) action(i);
        } else {
            auto indices = iota(begin, end);
            auto jobs = settings.workUnitSize == 0
                ? parallel(indices)
                : parallel(indices, settings.workUnitSize);

            foreach (i; jobs) action(i);
        }
    }

    void each(R, F)(auto ref R source, scope F action) const {
        import std.traits : isAssociativeArray, isIntegral;

        static if (isIntegral!R) {
            if (source > 0) each(0, source, action);
        } else static if (
            is(typeof(source.length) : size_t) &&
            is(typeof(source[size_t.init])) &&
            !isAssociativeArray!R
        ) {
            each(0, source.length, (size_t i) {
                static if (__traits(compiles, action(i, source[i]))) {
                    action(i, source[i]);
                } else {
                    action(source[i]);
                }
            });
        } else static if (is(typeof(source[]) == E[], E)) {
            each(source[], action);
        } else {
            import std.algorithm.iteration : serialEach = each;
            serialEach!action(source);
        }
    }
}

static assert(isDevice!CPU);

unittest {
    auto cpu = new CPU(CPU.Settings(parallel: false, parallelThreshold: 2));
    size_t[] order;
    auto record = (size_t i) { order ~= i; };
    cpu.each(3, 7, record);
    cpu.each(0, record);
    cpu.each(5, 5, record);
    auto automatic = new CPU(CPU.Settings(parallelThreshold: 4));
    automatic.each(3, record);
    assert(order == [3, 4, 5, 6, 0, 1, 2]);

    int[3] values = [1, 2, 3];
    cpu.each(values, (ref int value) { value *= 2; });
    assert(values == [2, 4, 6]);
}

unittest {
    import std.algorithm.iteration : filter;

    auto cpu = new CPU(CPU.Settings(parallelThreshold: 2));
    int[] values = [1, 2, 3, 4, 5];
    int next = 10;
    cpu.each(values.filter!(x => x % 2), (ref int value) { value = next++; });
    assert(values == [10, 2, 11, 4, 12]);
}

unittest {
    auto cpu = new CPU(CPU.Settings(parallelThreshold: 2, workUnitSize: 7));
    auto values = new size_t[4099];
    cpu.each(values.length, (size_t i) { values[i] += i; });
    cpu.each(values, (size_t i, ref size_t value) { value += i + 1; });
    foreach (i, value; values)
        assert(value == 2 * i + 1);
}

unittest {
    import std.exception : assertThrown;

    auto cpu = new CPU(CPU.Settings(parallelThreshold: 2));
    assertThrown!Exception(cpu.each(128, (size_t i) {
        if (i == 42) throw new Exception("iteration failed");
    }));
}
