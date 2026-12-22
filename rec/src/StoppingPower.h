// NA6PCCopyright
#pragma once
#include "NA6PTrackPar.h"

namespace na6p::transport
{
// Derivatives are for a fixed number of substeps. The second derivative
// variable is log(abs(rho L)), including the sign of the flight in dE.
struct Loss {
  double p, energy;
  double dEdE = 1., dEdLogL = 0.;
};

inline bool integrateLoss(Loss& out, double momentum, double mass, int charge2,
                          double rhoL, double density, double z, double za)
{
  if (!(momentum > 0. && mass > 0. && density > 0. && za > 0. && z > 0.)) {
    return false;
  }
  out = {momentum, std::hypot(momentum, mass)};
  const double excitation = 1.e-9 * (z < 13. ? 12. * z + 7. : 9.76 * z + 58.8 * std::pow(z, -.19));
  const double plasma = std::log(28.816e-9 * std::sqrt(density * za) / excitation);
  constexpr double x1 = .2 * 2.303, x2 = 3. * 2.303;
  const double k = .307075e-3 * za * charge2;
  int n = 1;
  for (int i = 0; i < n; ++i) {
    const double bg = std::min(out.p / mass, double(NA6PTrackPar::kMaxBetaGammaELoss));
    const double x = std::log(bg);
    double densityTerm = 0., slope = 0.;
    if (x > x1) {
      densityTerm = plasma + x - .5;
      slope = 1.;
      if (x < x2) {
        const double r = (x2 - x) / (x2 - x1);
        const double a = (.5 - plasma - x1) * r * r;
        densityTerm += a * r;
        slope -= 3. * a / (x2 - x1);
      }
    }
    const double invBeta2 = 1. + 1. / (bg * bg);
    const double power = std::max(0., k * (invBeta2 * (std::log(.001022 * bg * bg / excitation) - densityTerm) - 1.));
    if (!i) {
      const double fraction = std::abs(rhoL * power) / (out.energy - mass);
      n += int(std::min(double(NA6PTrackPar::MaxELossIter - 1), fraction * NA6PTrackPar::ELoss2EKinThreshInv));
      rhoL /= n;
    }
    const double delta = rhoL * power;
    double jac = 1.;
    if (power > 0. && bg < NA6PTrackPar::kMaxBetaGammaELoss) {
      const double dPowerDx = k * (2. - slope) * invBeta2 - 2. * (power + k) / (1. + bg * bg);
      jac += rhoL * dPowerDx * out.energy / (out.p * out.p);
    }
    out.dEdE *= jac;
    out.dEdLogL = jac * out.dEdLogL + delta;
    out.energy += delta;
    if (!(out.energy > mass)) {
      return false;
    }
    out.p = std::sqrt((out.energy - mass) * (out.energy + mass));
  }
  return out.p >= .01 && std::isfinite(out.p);
}
} // namespace na6p::transport
