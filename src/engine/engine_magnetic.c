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

// Caciagli et al., JMMM 456 (2018), 423-432, Sec. 3, Eqs. (3)-(6).
// Uniform axial magnetization. h is the half-length; G[i,j] = dB_i/dx_j.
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
    double sum = R+rho, gamma = (rho-R)/sum;
    for (int end = -1; end <= 1; end += 2) {
      double u = z+end*h, d = hypot(sum,u);
      double k = hypot(rho-R,u)/d;               // paper's complementary modulus
      double m = 4*(R/d)*(rho/d);                // Mathematica elliptic parameter 1-k^2
      double K = cel(k, 1, 1, 1);
      double E = cel(k, 1, 1, k*k);
      // D = (K-E)/m, evaluated under the integral to avoid cancellation.
      double D = cel(k, 1, 0, 1);
      double P1 = K - 2*D;
      double radial_derivative = E/(k*k) - 2*D;
      if (m < 1e-4) {
        // Eq. (4) at small m. radial_derivative = -P1 - 2m dP1/dm.
        double a = -1.57079632679489661923*m/8;
        P1 = a*(1 + m*(3./4 + m*(75./128 + m*245./512)));
        radial_derivative = -a*(3 + m*(15./4 + m*(525./128 + m*2205./512)));
      }

      // P2 = (K - gamma*Pi(1-gamma^2,m))/(1-gamma), as in cyl_field_grad.
      // Scale Pi before evaluating it to keep its divergent factor out of the arithmetic.
      double P2;
      if (gamma == 0) {
        P2 = K;  // endpoint jumps cancel outside the cylinder's axial span
      } else if (gamma > 0.9 || (gamma > 0 && m < 1e-4)) {
        // Combined integral of Eq. (4), Appendix A, for nearly cancelling K and gamma*Pi.
        P2 = cel(k, gamma, 1, -1);
      } else {
        double g = fabs(gamma);
        double gamma_pi = copysign(cel(k, g, g, 1), gamma);
        P2 = (K - gamma_pi)/(1-gamma);
      }

      double factor = end*scale*R/d;
      br += factor*P1;
      bz += factor*(u/sum)*P2;
      if (G) {
        // Differentiate the two endpoint terms in Eq. (3) w.r.t. z.
        // Cancelling k^2-gamma^2 analytically retains the u=0 end-plane limit.
        brz += factor*(u/d)/d*radial_derivative;
        bzz += factor*(sum/d)/d*((1+gamma)*D - gamma*E/(k*k));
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
