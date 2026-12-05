// Copyright 2021 DeepMind Technologies Limited
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#ifndef MUJOCO_SRC_ENGINE_ENGINE_MAGNETIC_H_
#define MUJOCO_SRC_ENGINE_ENGINE_MAGNETIC_H_

#include <mujoco/mjtype.h>

// Local B and optional Cartesian Jacobian for a uniformly magnetised cylinder.
// Returns zero on the ideal sidewall or on an end face with transverse magnetisation.
int mj_fieldCylinder(mjtNum B[3], mjtNum G[9], const mjtNum x[3],
                     mjtNum radius, mjtNum halfheight, const mjtNum magnetization[3]);

#endif
