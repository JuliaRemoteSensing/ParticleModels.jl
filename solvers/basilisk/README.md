# Optional Basilisk driver

`raindrop.c` is an original Basilisk C driver under [GPL-3.0-only](COPYING).
The Julia package outside this driver remains under its MIT license. Julia
launches the independently built solver as a subprocess and reads its data
files. No Basilisk code or binaries are bundled in the Julia package. The
Dockerfile builds the solver toolchain locally from the official upstream
source; this project does not publish a prebuilt Basilisk container.

- [Basilisk installation](https://basilisk.fr/src/INSTALL)
- [Upstream Basilisk license](https://basilisk.fr/src/COPYING)
