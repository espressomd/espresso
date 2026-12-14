#
# Copyright (C) 2018-2026 The ESPResSo project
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

import os
import shlex

_local_gcc = os.environ.get("LOCAL_GCC_VERSION", "15")
_local_cuda = os.environ.get("LOCAL_CUDA_VERSION", "13.4")
_local_nvcc = f"/usr/local/cuda-{_local_cuda}/bin/nvcc"

_eessi_script = os.environ.get("ESPRESSO_EESSI_SCRIPT", "")
_eessi_modules = os.environ.get("ESPRESSO_EESSI_MODULES", "").split()
if _eessi_script and not _eessi_modules:
    raise RuntimeError(
        "ESPRESSO_EESSI_SCRIPT is set but ESPRESSO_EESSI_MODULES is empty."
    )

if _eessi_script:
    _eessi_prepare_cmds = [
        f"{{ source {shlex.quote(_eessi_script)}"
        f" && module load {shlex.join(_eessi_modules)}; }} 2>&1 || exit 1"
    ]
else:
    _eessi_prepare_cmds = [
        "echo 'EESSI environment not set; run the benchmarks via suite.sh'"
        " >&2; exit 1"
    ]

_local_environs = ["eessi-env"] if _eessi_script else ["local-env"]

site_configuration = {
    "systems": [
        {
            "name": "ant_cluster",
            "descr": "ICP university compute cluster",
            "hostnames": ["ant"],
            "modules_system": "lmod",
            "partitions": [
                {
                    "name": "debug",
                    "descr": "Debug compute nodes.",
                    "scheduler": "squeue",
                    "launcher": "srun",
                    "time_limit": "0d0h20m0s",
                    "access": ["--partition=debug"],
                    "environs": ["eessi-env"],
                    "features": ["debug"],
                    "resources": [
                        {
                            "name": "_rfm_gpu",
                            "options": ["--gres=gpu:{num_gpus_per_node}"],
                        },
                    ],
                },
                {
                    "name": "compute",
                    "descr": "Production compute nodes with GPU access.",
                    "scheduler": "squeue",
                    "launcher": "srun",
                    "time_limit": "0d2h0m0s",
                    "environs": ["eessi-env"],
                    "features": ["compute"],
                    "resources": [
                        {
                            "name": "_rfm_gpu",
                            "options": ["--gres=gpu:{num_gpus_per_node}"],
                        },
                    ],
                },
            ],
        },
        {
            "name": "local",
            "descr": "Local system",
            "hostnames": [".*"],
            "partitions": [
                {
                    "name": "default",
                    "descr": "Default partition",
                    "scheduler": "local",
                    "launcher": "local",
                    "environs": _local_environs,
                    "max_jobs": 1,
                }
            ],
        },
    ],
    "environments": [
        {
            "name": "local-env",
            "cc": f"gcc-{_local_gcc}",
            "cxx": f"g++-{_local_gcc}",
            "nvcc": _local_nvcc,
            "env_vars": [["CUDAHOSTCXX", f"g++-{_local_gcc}"]],
        },
        {
            "name": "eessi-env",
            "cc": "gcc",
            "cxx": "g++",
            "prepare_cmds": _eessi_prepare_cmds,
        },
    ],
    "logging": [
        {
            "handlers": [
                {
                    "type": "file",
                    "name": "${RFM_PREFIX}/reframe.log",
                    "level": "info",
                    "format": "[%(asctime)s] %(levelname)s: "
                    "%(check_info)s: %(message)s",
                    "append": False,
                }
            ] if "RFM_PREFIX" in os.environ else [],
            "handlers_perflog": [
                {
                    "type": "filelog",
                    "prefix": "%(check_system)s/%(check_partition)s",
                    "level": "info",
                    "format": "%(check_result)s,"
                    "%(check_descr)s,"
                    "%(check_job_completion_time)s,"
                    "%(hostname)s,"
                    "%(check_system)s:%(check_partition)s,"
                    "%(check_environ)s,"
                    "%(check_num_tasks)s,"
                    "%(check_num_tasks_per_core)s,"
                    "%(check_num_tasks_per_node)s,"
                    "%(check_perf_value)s,"
                    "%(check_perf_unit)s,"
                    "%(check_perf_var)s,"
                    "%(check_espresso_commit)s,"
                    "%(check_build_config)s,"
                    "%(check_espresso_ref)s",
                    "append": True,
                }
            ],
            "perflog_multiline": True,
        }
    ],
}
