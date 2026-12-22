// NA6PCCopyright
#pragma once
#include "NA6PTrackPar.h"

namespace na6p::transport
{
using Vec = std::array<double, 3>;
inline Vec cross(const Vec& a, const Vec& b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// Local helix parameter t = signed path length * initial pXZ/p.
// u = momentum / initial pXZ, dr/dt = u, du/dt = w cross u.
// The map is sampled once per propagation step, at the incoming position.
inline bool step(NA6PTrackPar& ref, float z, const float* field, double (*F)[5] = nullptr, const float (*grad)[3] = nullptr)
{
  const double tx = ref.getTx(), q = ref.getQ2Pxz(), dz = double(z) - ref.getZ();
  if (std::abs(tx) > NA6PTrackPar::kAlmost1F) {
    return false;
  }
  const Vec u{tx, ref.getTy(), std::sqrt(1. - tx * tx)};
  const double k = ref.getCharge() ? NA6PTrackPar::kB2C : 0.;
  const Vec w{k * q * field[0], k * q * field[1], k * q * field[2]};
  const Vec a = cross(w, u), b = cross(w, a);
  const double w2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
  double t = dz / u[2];
  Vec v, r;
  double S, C, D, dS, dC, dD;
  for (int iter = 0;; ++iter) {
    if (iter == 10) {
      return false;
    }
    // Rodrigues coefficients and derivatives with respect to h = angle squared.
    const double h = t * t * w2;
    if (h < 0.01) {
      S = 1. + h * (-1. / 6 + h * (1. / 120 + h * (-1. / 5040 + h / 362880)));
      C = .5 + h * (-1. / 24 + h * (1. / 720 + h * (-1. / 40320 + h / 3628800)));
      D = 1. / 6 + h * (-1. / 120 + h * (1. / 5040 + h * (-1. / 362880 + h / 39916800)));
      dS = -1. / 6 + h * (2. / 120 + h * (-3. / 5040 + 4 * h / 362880));
      dC = -1. / 24 + h * (2. / 720 + h * (-3. / 40320 + 4 * h / 3628800));
      dD = -1. / 120 + h * (2. / 5040 + h * (-3. / 362880 + 4 * h / 39916800));
    } else {
      const double angle = std::sqrt(h), cosine = std::cos(angle);
      S = std::sin(angle) / angle;
      C = (1. - cosine) / h;
      D = (1. - S) / h;
      dS = .5 * (cosine - S) / h;
      dC = (.5 * S - C) / h;
      dD = -(dS + D) / h;
    }
    for (int i = 0; i < 3; ++i) {
      v[i] = u[i] + t * (S * a[i] + t * C * b[i]);
      r[i] = t * (u[i] + t * (C * a[i] + t * D * b[i]));
    }
    if (!(v[2] > 1.e-8)) {
      return false;
    }
    if (std::abs(r[2] - dz) < 1.e-10) {
      break;
    }
    t += (dz - r[2]) / v[2];
  }
  const double inv = 1. / std::sqrt(v[0] * v[0] + v[2] * v[2]);
  if (std::abs(v[0] * inv) > NA6PTrackPar::kAlmost1F) {
    return false;
  }
  if (F) {
    const Vec acc = cross(w, v);
    for (int j = 0; j < 5; ++j) {
      Vec du{}, dw{};
      if (j == 2) {
        du = {1., 0., -tx / u[2]};
      } else if (j == 3) {
        du[1] = 1.;
      }
      double dh = 0.;
      for (int i = 0; i < 3; ++i) {
        dw[i] = j == 4 ? k * field[i] : (j < 2 && grad ? k * q * grad[j][i] : 0.);
        dh += 2 * t * t * w[i] * dw[i];
      }
      Vec da = cross(dw, u), db = cross(dw, a);
      const Vec wdu = cross(w, du);
      for (int i = 0; i < 3; ++i) {
        da[i] += wdu[i];
      }
      const Vec wda = cross(w, da);
      Vec dr, dv;
      for (int i = 0; i < 3; ++i) {
        db[i] += wda[i];
        dr[i] = t * (du[i] + t * (C * da[i] + dC * dh * a[i] + t * (D * db[i] + dD * dh * b[i])));
        dv[i] = du[i] + t * (S * da[i] + dS * dh * a[i] + t * (C * db[i] + dC * dh * b[i]));
      }
      // Implicit derivative of r_z(t)=dz keeps the target plane fixed.
      const double dt = -dr[2] / v[2];
      for (int i = 0; i < 3; ++i) {
        dv[i] += acc[i] * dt;
      }
      const double normDeriv = (v[0] * dv[0] + v[2] * dv[2]) * inv * inv;
      F[0][j] = (j == 0) + dr[0] + v[0] * dt;
      F[1][j] = (j == 1) + dr[1] + v[1] * dt;
      F[2][j] = inv * (dv[0] - v[0] * normDeriv);
      F[3][j] = inv * (dv[1] - v[1] * normDeriv);
      F[4][j] = inv * ((j == 4) - q * normDeriv);
    }
  }
  ref.setZ(z);
  ref.setX(ref.getX() + r[0]);
  ref.setY(ref.getY() + r[1]);
  ref.setTx(v[0] * inv);
  ref.setTy(v[1] * inv);
  ref.setQ2Pxz(q * inv);
  return true;
}
} // namespace na6p::transport
