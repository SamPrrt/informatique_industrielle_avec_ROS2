// Modèles géométriques du système 5 barres.
// Voir include/five_bars_kinematics/kinematics.hpp pour les conventions.

#include "five_bars_kinematics/kinematics.hpp"

#include <cmath>

namespace five_bars_kinematics
{

std::optional<PenPosition> forwardKinematics(const JointAngles & q, const Geometry & geometry)
{
  // 1. Coudes A2 et A4 (A1 en (0, 0), A5 en (l0, 0))
  const double x2 = geometry.l1 * std::cos(q.q1);
  const double y2 = geometry.l1 * std::sin(q.q1);
  const double x4 = geometry.l0 + geometry.l4 * std::cos(q.q4);
  const double y4 = geometry.l4 * std::sin(q.q4);

  // 2. A3 est à l2 de A2 et à l3 de A4 : intersection de deux cercles.
  //    Pas de solution si les cercles ne se coupent pas.
  const double d = std::hypot(x4 - x2, y4 - y2);
  if (d > geometry.l2 + geometry.l3 || d < std::abs(geometry.l2 - geometry.l3)) {
    return std::nullopt;
  }

  // 3. Projection de A3 sur (A2A4) : a le long de A2A4, h la hauteur (Pythagore)
  const double a = (geometry.l2 * geometry.l2 - geometry.l3 * geometry.l3 + d * d) / (2.0 * d);
  const double h = std::sqrt(geometry.l2 * geometry.l2 - a * a);

  // 4. A3 à gauche de A2->A4 : u le long de A2A4, n = u tourné de +90°
  const double ux = (x4 - x2) / d;
  const double uy = (y4 - y2) / d;
  const double x3 = x2 + a * ux - h * uy;
  const double y3 = y2 + a * uy + h * ux;

  // 5. Stylo décalé de A3 dans le repère de l'avant-bras gauche (u2, v2)
  const double u2x = (x3 - x2) / geometry.l2;
  const double u2y = (y3 - y2) / geometry.l2;
  const double x = x3 + geometry.pen_dx * u2x - geometry.pen_dy * u2y;
  const double y = y3 + geometry.pen_dx * u2y + geometry.pen_dy * u2x;

  return PenPosition{x, y};
}

std::optional<JointAngles> inverseKinematics(const PenPosition & p, const Geometry & geometry)
{
  // 1. Le stylo vu depuis A2 : distance r et angle phi constants
  const double px = geometry.l2 + geometry.pen_dx;
  const double r = std::hypot(px, geometry.pen_dy);
  const double phi = std::atan2(geometry.pen_dy, px);

  // 2. A2 est à l1 de A1 et à r de P : intersection de deux cercles.
  //    Pas de solution si les cercles ne se coupent pas (ou si P est sur A1).
  const double D = std::hypot(p.x, p.y);
  if (D == 0.0 || D > geometry.l1 + r || D < std::abs(geometry.l1 - r)) {
    return std::nullopt;
  }
  const double a = (geometry.l1 * geometry.l1 - r * r + D * D) / (2.0 * D);
  const double h = std::sqrt(geometry.l1 * geometry.l1 - a * a);

  //    A2 à gauche de A1->P : w le long de A1P, n1 = w tourné de +90°
  const double wx = p.x / D;
  const double wy = p.y / D;
  const double x2 = a * wx - h * wy;
  const double y2 = a * wy + h * wx;
  const double q1 = std::atan2(y2, x2);

  // 3. Direction de l'avant-bras gauche : celle de A2P moins phi
  const double theta2 = std::atan2(p.y - y2, p.x - x2) - phi;
  const double x3 = x2 + geometry.l2 * std::cos(theta2);
  const double y3 = y2 + geometry.l2 * std::sin(theta2);

  // 4. A4 est à l4 de A5 et à l3 de A3 : intersection de deux cercles
  const double E = std::hypot(x3 - geometry.l0, y3);
  if (E == 0.0 || E > geometry.l4 + geometry.l3 || E < std::abs(geometry.l4 - geometry.l3)) {
    return std::nullopt;
  }
  const double b = (geometry.l4 * geometry.l4 - geometry.l3 * geometry.l3 + E * E) / (2.0 * E);
  const double k = std::sqrt(geometry.l4 * geometry.l4 - b * b);

  //    A4 à droite de A5->A3 : e le long de A5A3, n2 = e tourné de +90°, d'où -k
  const double ex = (x3 - geometry.l0) / E;
  const double ey = y3 / E;
  const double x4 = geometry.l0 + b * ex + k * ey;
  const double y4 = b * ey - k * ex;
  const double q4 = std::atan2(y4, x4 - geometry.l0);

  return JointAngles{q1, q4};
}

}  // namespace five_bars_kinematics
