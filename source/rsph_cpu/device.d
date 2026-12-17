module rsph_cpu.device;

import rsph.device : Device, isDevice;

@Device class CPU {}
static assert(isDevice!CPU);
