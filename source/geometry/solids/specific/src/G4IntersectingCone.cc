//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
// Implementation of G4IntersectingCone, a utility class which calculates
// the intersection of an arbitrary line with a fixed cone
//
// Author: David C. Williams (UCSC), 1998
// --------------------------------------------------------------------

#include "G4IntersectingCone.hh"

#include "G4GeometryTolerance.hh"

// Constructor
//
G4IntersectingCone::G4IntersectingCone(const G4double r[2], const G4double z[2])
{
  const G4double halfCarTolerance = 0.5 * G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();

  // What type of cone are we?
  //
  type1 = (std::abs(z[1] - z[0]) > std::abs(r[1] - r[0]));

  if (type1)  // tube like
  {
    B = (r[1] - r[0]) / (z[1] - z[0]);
    A = B == 0. ? r[0] : (r[0] * z[1] - r[1] * z[0]) / (z[1] - z[0]);
  }
  else  // disk like
  {
    B = (z[1] - z[0]) / (r[1] - r[0]);
    A = B == 0. ? z[0] : (z[0] * r[1] - z[1] * r[0]) / (r[1] - r[0]);
  }
  B2 = B * B;

  // Calculate extent
  //
  rLo = std::min(r[0], r[1]) - halfCarTolerance;
  rHi = std::max(r[0], r[1]) + halfCarTolerance;
  zLo = std::min(z[0], z[1]) - halfCarTolerance;
  zHi = std::max(z[0], z[1]) + halfCarTolerance;
}

// Fake default constructor - sets only member data and allocates memory
//                            for usage restricted to object persistency.
//
G4IntersectingCone::G4IntersectingCone(__void__&) : zLo(0.), zHi(0.), rLo(0.), rHi(0.), A(0.), B(0.)
{}

// HitOn
//
// Check r or z extent, as appropriate, to see if the point is possibly
// on the cone.
//
G4bool G4IntersectingCone::HitOn(const G4double r, const G4double z) const
{
  //
  // Be careful! The inequalities cannot be "<=" and ">=" here without
  // punching a tiny hole in our shape!
  //
  if (type1)
  {
    if (z < zLo || z > zHi)
    {
      return false;
    }
  }
  else
  {
    if (r < rLo || r > rHi)
    {
      return false;
    }
  }

  return true;
}

// LineHitsCone
//
// Calculate the intersection of a line with our conical surface, ignoring
// any phi division
//
G4int G4IntersectingCone::LineHitsCone(const G4ThreeVector& p, const G4ThreeVector& v, G4double* s1,
                                       G4double* s2) const
{
  if (type1)
  {
    return LineHitsCone1(p, v, s1, s2);
  }
  return LineHitsCone2(p, v, s1, s2);
}

G4int G4IntersectingCone::LineHitsCylinder(const G4ThreeVector& p, const G4ThreeVector& v,
                                           G4double* s1, G4double* s2) const
{
  static const G4double EPS = DBL_EPSILON;
  const G4double x0 = p.x(), y0 = p.y();
  const G4double tx = v.x(), ty = v.y();
  const G4double a = tx * tx + ty * ty;
  if (a < 1 / kInfinity)
  {
    return 0;
  }

  const G4double b = x0 * tx + y0 * ty;
  const G4double c = x0 * x0 + y0 * y0 - A * A;
  const G4double cross = x0 * ty - y0 * tx;
  G4double radical = a * A * A - cross * cross;
  if (radical < -0.5 * EPS * std::fabs(b))
  {
    return 0;
  }
  if (radical < 0.5 * EPS * std::fabs(b))
  {
    *s1 = -b / a;
    return 1;
  }

  radical = std::sqrt(radical);
  const G4double q = -(b + (b < 0. ? -radical : radical));
  const G4double sa = q / a;
  const G4double sb = c / q;
  if (sa < sb)
  {
    *s1 = sa;
    *s2 = sb;
  }
  else
  {
    *s1 = sb;
    *s2 = sa;
  }

  // A tolerated surface departure/entry can have its exact root behind
  // the finite cylinder. Keep the origin available to the face normal test.
  //
  static const G4double tolerance = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();
  if (std::abs(c) <= tolerance * A && p.z() >= zLo && p.z() <= zHi)
  {
    G4double& near = std::abs(*s1) < std::abs(*s2) ? *s1 : *s2;
    if (near < 0.)
    {
      near = 0.;
    }
  }
  return 2;
}

// LineHitsCone1
//
// Calculate the intersections of a line with a conical surface. Only
// suitable if zPlane[0] != zPlane[1].
//
// Equation of a line:
//
//       x = x0 + s*tx      y = y0 + s*ty      z = z0 + s*tz
//
// Equation of a conical surface:
//
//       x**2 + y**2 = (A + B*z)**2
//
// Solution is quadratic:
//
//  a*s**2 + b*s + c = 0
//
// where:
//
//  a = tx**2 + ty**2 - (B*tz)**2
//
//  b = 2*( px*vx + py*vy - B*(A + B*pz)*vz )
//
//  c = x0**2 + y0**2 - (A + B*z0)**2
//
// Notice, that if a < 0, this indicates that the two solutions (assuming
// they exist) are in opposite cones (that is, given z0 = -A/B, one z < z0
// and the other z > z0). For our shapes, the invalid solution is one
// which produces A + Bz < 0, or the one where Bz is smallest (most negative).
// Since Bz = B*s*tz, if B*tz > 0, we want the largest s, otherwise,
// the smaller.
//
// If there are two solutions on one side of the cone, we want to make
// sure that they are on the "correct" side, that is A + B*z0 + s*B*tz >= 0.
//
// If a = 0, we have a linear problem: s = c/b, which again gives one solution.
// This should be rare.
//
// For b*b - 4*a*c = 0, we also have one solution, which is almost always
// a line just grazing the surface of a the cone, which we want to ignore.
// However, there are two other, very rare, possibilities:
// a line intersecting the z axis and either:
//       1. At the same angle std::atan(B) to just miss one side of the cone, or
//       2. Intersecting the cone apex (0,0,-A/B)
// We *don't* want to miss these! How do we identify them? Well, since
// this case is rare, we can at least swallow a little more CPU than we would
// normally be comfortable with. Intersection with the z axis means
// x0*ty - y0*tx = 0. Case (1) means a==0, and we've already dealt with that
// above. Case (2) means a < 0.
//
// Now: x0*tx + y0*ty = 0 in terms of roundoff error. We can write:
//             Delta = x0*tx + y0*ty
//             b = 2*( Delta - B*(A + B*z0)*tz )
// For:
//             b*b - 4*a*c = epsilon
// where epsilon is small, then:
//             Delta = epsilon/2/B
//
G4int G4IntersectingCone::LineHitsCone1(const G4ThreeVector& p, const G4ThreeVector& v,
                                        G4double* s1, G4double* s2) const
{
  static const G4double EPS = DBL_EPSILON;  // Precision constant,
                                            // originally it was 1E-6
  G4double x0 = p.x(), y0 = p.y(), z0 = p.z();
  G4double tx = v.x(), ty = v.y(), tz = v.z();

  if (B == 0.)
  {
    return LineHitsCylinder(p, v, s1, s2);
  }

  const G4double radius = A + B * z0;
  const G4double vzRadius = B * tz;
  G4double a = tx * tx + ty * ty - vzRadius * vzRadius;
  G4double b = 2. * (x0 * tx + y0 * ty - radius * vzRadius);
  G4double c = x0 * x0 + y0 * y0 - radius * radius;

  // Evaluate the discriminant geometrically to retain shallow crossings.
  //
  const G4double cross = x0 * ty - y0 * tx;
  const G4double dx = radius * tx - vzRadius * x0;
  const G4double dy = radius * ty - vzRadius * y0;
  G4double radical = 4. * (dx * dx + dy * dy - cross * cross);
  // Near a generator, keep the discriminant consistent with the rounded
  // coefficients to avoid manufacturing a finite intersection.
  if (std::fabs(a) <= 32. * EPS * (tx * tx + ty * ty + vzRadius * vzRadius))
  {
    radical = std::fma(-4. * a, c, b * b);
  }

  if (radical < -EPS * std::fabs(b))
  {
    return 0;
  }  // No solution

  if (radical < EPS * std::fabs(b))
  {
    //
    // The radical is roughly zero: check for special, very rare, cases
    //
    if (std::fabs(a) > 1 / kInfinity)
    {
      if (B == 0.)
      {
        return 0;
      }
      if (std::fabs(x0 * ty - y0 * tx) < std::fabs(EPS / B))
      {
        *s1 = -0.5 * b / a;
        return 1;
      }
      return 0;
    }
  }
  else
  {
    radical = std::sqrt(radical);
  }

  if (a > 1 / kInfinity)
  {
    G4double sa, sb, q = -0.5 * (b + (b < 0 ? -radical : +radical));
    sa = q / a;
    sb = c / q;
    if (sa < sb)
    {
      *s1 = sa;
      *s2 = sb;
    }
    else
    {
      *s1 = sb;
      *s2 = sa;
    }
    if (A + B * (z0 + (*s1) * tz) < 0)
    {
      // Roundoff near the apex can put only the first root on the other cone.
      //
      *s1 = *s2;
      return A + B * (z0 + (*s1) * tz) < 0 ? 0 : 1;
    }
    return 2;
  }
  if (a < -1 / kInfinity)
  {
    G4double sa, sb, q = -0.5 * (b + (b < 0 ? -radical : +radical));
    sa = q / a;
    sb = c / q;
    *s1 = (B * tz > 0) ^ (sa > sb) ? sb : sa;

    const G4double hitZ = z0 + *s1 * tz;
    const G4double hitR = A + B * hitZ;
    if (*s1 > 0. && (hitZ < zLo || hitZ > zHi) && hitR >= rLo && hitR <= rHi)
    {
      // A grazing axial ray can meet a shallow cone just beyond its end.
      // Snap to the end plane only within radial surface tolerance.
      //
      static const G4double tolerance =
        0.5 * G4GeometryTolerance::GetInstance()->GetSurfaceTolerance();
      const G4double endZ = hitZ < zLo ? zLo + tolerance : zHi - tolerance;
      const G4double endS = (endZ - z0) / tz;
      if (std::abs((p + endS * v).perp() - (A + B * endZ)) <= tolerance)
      {
        *s1 = endS;
      }
    }
    return 1;
  }

  if (std::fabs(b) < 1 / kInfinity)
  {
    return 0;
  }

  *s1 = -c / b;
  if (A + B * (z0 + (*s1) * tz) < 0)
  {
    return 0;
  }
  return 1;
}

// LineHitsCone2
//
// See comments under LineHitsCone1. In this routine, case2, we have:
//
//   Z = A + B*R
//
// The solution is still quadratic:
//
//  a = tz**2 - B*B*(tx**2 + ty**2)
//
//  b = 2*( (z0-A)*tz - B*B*(x0*tx+y0*ty) )
//
//  c = ( (z0-A)**2 - B*B*(x0**2 + y0**2) )
//
// The rest is much the same, except some details.
//
// a > 0 now means we intersect only once in the correct hemisphere.
//
// a > 0 ? We only want solution which produces R > 0.
// since R = (z0+s*tz-A)/B, for tz/B > 0, this is the largest s
//          for tz/B < 0, this is the smallest s
// thus, same as in case 1 ( since sign(tz/B) = sign(tz*B) )
//
G4int G4IntersectingCone::LineHitsCone2(const G4ThreeVector& p, const G4ThreeVector& v,
                                        G4double* s1, G4double* s2) const
{
  static const G4double EPS = DBL_EPSILON;  // Precision constant,
                                            // originally it was 1E-6
  G4double x0 = p.x(), y0 = p.y(), z0 = p.z();
  G4double tx = v.x(), ty = v.y(), tz = v.z();

  // Special case which might not be so rare: B = 0 (precisely)
  //
  if (B == 0)
  {
    if (std::fabs(tz) < 1 / kInfinity)
    {
      return 0;
    }

    *s1 = (A - z0) / tz;
    return 1;
  }

  const G4double z = z0 - A;
  G4double a = tz * tz - B2 * (tx * tx + ty * ty);
  G4double b = 2. * (z * tz - B2 * (x0 * tx + y0 * ty));
  G4double c = z * z - B2 * (x0 * x0 + y0 * y0);

  // Evaluate the discriminant geometrically to retain shallow crossings.
  //
  const G4double cross = x0 * ty - y0 * tx;
  const G4double dx = z * tx - tz * x0;
  const G4double dy = z * ty - tz * y0;
  G4double radical = 4. * B2 * (dx * dx + dy * dy - B2 * cross * cross);
  if (std::fabs(a) <= 32. * EPS * (tz * tz + B2 * (tx * tx + ty * ty)))
  {
    // Near a generator, factor the coefficients as well as the discriminant.
    // Subtracting squared coordinates loses the entry point near the apex.
    const G4double r = p.perp();
    const G4double vt = std::sqrt(tx * tx + ty * ty);
    // Keep the radial speed consistent with vt for meridional rays.
    const G4double vr =
      r > 0. ? std::copysign(std::sqrt(std::max(0., tx * tx + ty * ty - (cross / r) * (cross / r))),
                             x0 * tx + y0 * ty)
             : 0.;
    const G4double dr = std::fma(-B, r, z);
    a = std::fma(-B, vt, tz) * std::fma(B, vt, tz);
    b = dr * std::fma(B, vr, tz) + std::fma(B, r, z) * std::fma(-B, vr, tz);
    c = dr * std::fma(B, r, z);
    radical = std::fma(-4. * a, c, b * b);
  }

  if (radical < -EPS * std::fabs(b))
  {
    return 0;
  }  // No solution

  if (radical < EPS * std::fabs(b))
  {
    //
    // The radical is roughly zero: check for special, very rare, cases
    //
    if (std::fabs(a) > 1 / kInfinity)
    {
      if (std::fabs(x0 * ty - y0 * tx) < std::fabs(EPS / B))
      {
        *s1 = -0.5 * b / a;
        return 1;
      }
      return 0;
    }
  }
  else
  {
    radical = std::sqrt(radical);
  }

  if (a < -1 / kInfinity)
  {
    G4double sa, sb, q = -0.5 * (b + (b < 0 ? -radical : +radical));
    sa = q / a;
    sb = c / q;
    if (sa < sb)
    {
      *s1 = sa;
      *s2 = sb;
    }
    else
    {
      *s1 = sb;
      *s2 = sa;
    }
    if ((z0 + (*s1) * tz - A) / B < 0)
    {
      // Roundoff near the apex can put only the first root on the other cone.
      //
      *s1 = *s2;
      return (z0 + (*s1) * tz - A) / B < 0 ? 0 : 1;
    }
    return 2;
  }
  if (a > 1 / kInfinity)
  {
    G4double sa, sb, q = -0.5 * (b + (b < 0 ? -radical : +radical));
    sa = q / a;
    sb = c / q;
    *s1 = (tz * B > 0) ^ (sa > sb) ? sb : sa;
    return 1;
  }

  if (std::fabs(b) < 1 / kInfinity)
  {
    return 0;
  }

  *s1 = -c / b;
  if ((z0 + (*s1) * tz - A) / B < 0)
  {
    return 0;
  }
  return 1;
}
