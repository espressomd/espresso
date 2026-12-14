#
# Copyright (C) 2013-2026 The ESPResSo project
#
# This file is part of ESPResSo.
#
# ESPResSo is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ESPResSo is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

"""
Print the newest version of each module that ESPResSo needs to be built,
as ``module -t spider`` lists them after sourcing an EESSI init script.
suite.sh passes the printed names to reframe_config.py, which loads them.

Usage:
    find_newest_modules.py INIT_SCRIPT [MODULE ...]

Without MODULE arguments, ``REQUIRED_MODULES`` are looked up. One full
module name (``<name>/<version>``) is printed per line, in input order.

Exit codes:
    0 (module names printed on stdout)
    1 (an error occurred; the reason is printed on stderr)
"""

import re
import subprocess
import sys

# EESSI (EasyBuild) names of the build dependencies of ESPResSo
REQUIRED_MODULES = [
    "GCC",
    "CUDA",
    "OpenMPI",
    "FFTW",
    "Boost.MPI",
    "CMake",
    "Python",
]

# "module" is a shell function defined by the init script, not a program.
INIT_FAILED = 3
NO_MODULE_SYSTEM = 4
MODULE_COMMAND = (
    f'source "$1" >/dev/null 2>&1 || exit {INIT_FAILED}; '
    f"type module >/dev/null 2>&1 || exit {NO_MODULE_SYSTEM}; "
    'module -t spider "$2"'
)


def version_key(version: str) -> tuple:
    """
    Natural sort key: digit runs compare as numbers, so that
    ``3.31.3-GCCcore-14.2.0`` > ``3.9.1-GCCcore-14.2.0``. ``re.split`` with
    a capture group alternates text and digits, so the types always line up.
    """
    return tuple(
        int(part) if i % 2 else part
        for i, part in enumerate(re.split(r"(\d+)", version))
    )


def parse_versions(name: str, listing: str) -> list[str]:
    """
    The versions of module ``name`` in the output of ``module -t spider``.
    The name must match exactly, so ``Boost`` does not pick up
    ``Boost.MPI`` and extensions or similarly named packages are skipped.
    """
    pattern = re.compile(rf"^{re.escape(name)}/(\S+)$")
    return [
        match[1]
        for line in listing.splitlines()
        if (match := pattern.match(line.strip()))
    ]


def newest_module(init_script: str, name: str) -> str | None:
    """The newest ``<name>/<version>``, or None (reason on stderr)."""
    # Module systems write their listings to stderr, so merge both streams.
    p = subprocess.run(
        ["bash", "-c", MODULE_COMMAND, "_", init_script, name],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if p.returncode == INIT_FAILED:
        print(f"Cannot source '{init_script}'", file=sys.stderr)
        return None
    if p.returncode == NO_MODULE_SYSTEM:
        print(f"Sourcing '{init_script}' does not define the 'module' "
              "command", file=sys.stderr)
        return None

    versions = parse_versions(name, p.stdout)
    if not versions:
        print(f"No {name} module found by 'module -t spider {name}' "
              f"(exit {p.returncode}):\n{p.stdout}", file=sys.stderr)
        return None
    return f"{name}/{max(versions, key=version_key)}"


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__, file=sys.stderr)
        return 1
    init_script, names = argv[0], argv[1:] or REQUIRED_MODULES

    modules = []
    for name in names:
        module = newest_module(init_script, name)
        if module is None:
            return 1
        modules.append(module)

    print("\n".join(modules))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
