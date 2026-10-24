BUILDFLAGS := "-Doptimize=ReleaseFast"

all: fmt
    @rm -f out.png
    @zig build {{BUILDFLAGS}} run

build: fmt
    @zig build {{BUILDFLAGS}}

fmt:
    @zig fmt --exclude zig-out --exclude zig-pkg .
