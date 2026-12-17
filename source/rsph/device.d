module rsph.device;

import std.traits : hasUDA;

/// Marks a compute device independently of the simulation it runs.
struct Device {}

enum isDevice(T) = hasUDA!(T, Device);
