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

#include "engine/engine_magnetic.h"

#include <float.h>
#include <math.h>

// Bulirsch's complete elliptic integral CEL(kc,p,c,s), positive-p branch.
// Pass sqrt(p) and s/sqrt(p) directly: this retains the one-sided limit
// near rho=R without squaring a small radial offset.
static double cel(double kc, double rootp, double c, double scaled_s) {
  double a = 1, product = kc;
  for (;;) {
    double old_c = c, old_a = a;
    c += scaled_s / rootp;
    double step = product / rootp;
    scaled_s = 2*(scaled_s + old_c*step);
    rootp += step;
    a += kc;
    if (fabs(old_a-kc) <= 1e-12*old_a) break;
    kc = 2*sqrt(product);
    product = kc*a;
  }
  return 1.57079632679489661923 * (scaled_s + c*a) / (a*(a+rootp));
}

// Derby & Olbert, Am. J. Phys. 78 (2010), Eqs. 2-4 and 11-12.
// Differentiating the axially integrated loop field with respect to z gives
// the difference of the loop fields at the ends. Curl and divergence then
// determine all remaining derivatives away from the bound surface current.
int mj_fieldCylinder(mjtNum B[3], mjtNum G[9], const mjtNum x[3],
                     mjtNum R, mjtNum h, mjtNum M) {
  double rho = hypot(x[0], x[1]), z = x[2], scale = 4e-7*M;
  double br = 0, bz = 0, brz = 0, bzz = 0;
  double side_tol = 8*(sizeof(mjtNum) == sizeof(float) ? FLT_EPSILON : DBL_EPSILON)*R;
  if (fabs(rho-R) <= side_tol && fabs(z) <= h+side_tol) return 0;

  if (rho < 1e-6*fmin(hypot(R,z-h), hypot(R,z+h))) {
    // Regular Taylor limit: Br = -rho B0'/2, Bz = B0 - rho^2 B0''/4.
    double b0 = 0, first = 0, second = 0;
    for (int end = -1; end <= 1; end += 2) {
      double u = z+end*h, d = hypot(R,u);
      double term = end*1.57079632679489661923*scale;
      b0 += term*u/d;
      first += term*(R/d)*(R/d)/d;
      second -= 3*term*(R/d)*(R/d)*(u/d)/(d*d);
    }
    br = -rho*first/2;
    bz = b0-rho*rho*second/4;
    bzz = first;
    brz = -rho*second/2;
  } else {
    double sum = R+rho, gamma = (R-rho)/sum;
    for (int end = -1; end <= 1; end += 2) {
      double u = z+end*h, d = hypot(sum,u), kc = hypot(R-rho,u)/d;
      double factor = end*scale*R/d;
      br += factor*cel(kc, 1, 1, -1);
      // At rho=R outside the magnet the two one-sided endpoint jumps cancel.
      double axial = gamma == 0 ? cel(kc,1,1,1)
                                 : cel(kc,fabs(gamma),1,copysign(1,gamma));
      bz += factor*(u/sum)*axial;
      if (G) {
        brz += factor*u/(d*d)*cel(kc,kc,-1,1/kc);
        bzz += factor*sum/(d*d)*cel(kc,kc,1,gamma/kc);
      }
    }
  }

  double c = rho ? x[0]/rho : 1, s = rho ? x[1]/rho : 0;
  B[0] = br*c; B[1] = br*s; B[2] = bz;
  if (G) {
    double azimuthal = rho ? br/rho : -bzz/2;
    double radial = -bzz-azimuthal;
    G[0] = radial*c*c + azimuthal*s*s;
    G[1] = G[3] = (radial-azimuthal)*c*s;
    G[4] = radial*s*s + azimuthal*c*c;
    G[2] = G[6] = brz*c;
    G[5] = G[7] = brz*s;
    G[8] = bzz;
  }
  return 1;
}
