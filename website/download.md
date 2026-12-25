## Download MrBayes

MrBayes may be downloaded as source code (recommended), or as a program that
is ready to use.

### Latest release

The [latest release](https://github.com/NBISweden/MrBayes/releases/latest) is
available on GitHub. It has the source code, for building MrBayes on Unix
systems, and programs for Windows and macOS (Apple silicon).

The programs are built without support for the
[Beagle](https://github.com/beagle-dev/beagle-lib) library and without MPI.
They work well for smaller analyses, but if you plan to run large analyses
using many parallel chains, you should use a version with MPI instead.

On macOS, Linux, and Windows Subsystem for Linux (WSL), MrBayes may also be
installed with the [Homebrew](https://brew.sh/) package manager. That version
supports both Beagle and MPI.

The [INSTALL](https://github.com/NBISweden/MrBayes/blob/master/INSTALL)
document and the [manual](manual.html) describe how to install the program.

### Older releases

Releases from 3.2.0 onwards are available on the [releases
page](https://github.com/NBISweden/MrBayes/releases) on GitHub.

### Development version

You may also download the [development
version](https://github.com/NBISweden/MrBayes/archive/develop.zip) (Zip
archive) from the [Git repository](https://github.com/NBISweden/MrBayes) on
GitHub. You have to compile it yourself, as described in its
[INSTALL](https://github.com/NBISweden/MrBayes/blob/develop/INSTALL)
document.
