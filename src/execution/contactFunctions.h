/**
 * @file contactFunctions.h
 * @brief Implements host/device contact forces, damping, friction, and elastic energy.
 */
#pragma once

#include "math/Vector3.h"

namespace fundem::execution
{

using math::Real;
using math::Vec3;

/** Combines two positive coefficients acting in series. */
FUNDEM_MATH_HD inline Real seriesCombination(Real first, Real second) noexcept
{
    if (first <= 0.0 || second <= 0.0)
    {
        return 0.0;
    }
    return first <= second ? first / (1.0 + first / second) : second / (1.0 + second / first);
}

/** Combines pair stiffness while preserving the deformable side of a fixed/deformable pair. */
FUNDEM_MATH_HD inline Real effectiveStiffness(Real first, Real second, bool firstInfiniteMass, bool secondInfiniteMass) noexcept
{
    if (firstInfiniteMass && secondInfiniteMass)
    {
        return 0.0;
    }
    if (firstInfiniteMass)
    {
        return second;
    }
    if (secondInfiniteMass)
    {
        return first;
    }
    return seriesCombination(first, second);
}

/** Returns the harmonic mean of two positive values. */
FUNDEM_MATH_HD inline Real harmonicMean(Real first, Real second) noexcept
{
    if (first <= 0.0 || second <= 0.0)
    {
        return 0.0;
    }
    return first <= second ? first / (0.5 + 0.5 * first / second) : second / (0.5 + 0.5 * second / first);
}

/** Returns scalar linear-spring energy. */
FUNDEM_MATH_HD inline Real springElasticEnergy(Real stiffness, Real deformation) noexcept { return stiffness > 0.0 ? 0.5 * stiffness * deformation * deformation : 0.0; }

/** Returns vector linear-spring energy. */
FUNDEM_MATH_HD inline Real springElasticEnergy(Real stiffness, const Vec3& deformation) noexcept { return stiffness > 0.0 ? math::dot(0.5 * deformation, stiffness * deformation) : 0.0; }

/** Distributes rigid-pair damping mass to one active level-set surface node by area. */
FUNDEM_MATH_HD inline Real nodalContactDampingMass(Real rigidPairEffectiveMass, Real nodeArea, Real activePatchArea) noexcept
{
    if (rigidPairEffectiveMass <= 0.0 || nodeArea <= 0.0 || activePatchArea <= 0.0)
    {
        return 0.0;
    }
    const Real areaFraction = nodeArea < activePatchArea ? nodeArea / activePatchArea : 1.0;
    return rigidPairEffectiveMass * areaFraction;
}

/** Returns rigid-body velocity at a world-space contact point. */
FUNDEM_MATH_HD inline Vec3 velocityAtContactPoint(const Vec3& position, const Vec3& velocity, const Vec3& angularVelocity, const Vec3& contactPoint) noexcept
{
    return velocity + math::cross(angularVelocity, contactPoint - position);
}

/** Returns first-body minus second-body velocity at a shared contact point. */
FUNDEM_MATH_HD inline Vec3 relativeVelocityAtContactPoint(const Vec3& firstPosition,
                                                          const Vec3& firstVelocity,
                                                          const Vec3& firstAngularVelocity,
                                                          const Vec3& secondPosition,
                                                          const Vec3& secondVelocity,
                                                          const Vec3& secondAngularVelocity,
                                                          const Vec3& contactPoint) noexcept
{
    const Vec3 firstRotationalVelocity = math::cross(firstAngularVelocity, contactPoint - firstPosition);
    const Vec3 secondRotationalVelocity = math::cross(secondAngularVelocity, contactPoint - secondPosition);
    return (firstVelocity - secondVelocity) + (firstRotationalVelocity - secondRotationalVelocity);
}

/** Converts restitution coefficient to the nondimensional linear dashpot factor. */
FUNDEM_MATH_HD inline Real contactDissipationFactor(Real restitutionCoefficient) noexcept
{
    if (restitutionCoefficient <= 0.0)
    {
        return 1.0;
    }
    const Real logarithm = math::detail::log(restitutionCoefficient);
    return -logarithm / math::detail::sqrt(logarithm * logarithm + math::pi * math::pi);
}

/** Returns the critical-damping-scaled dashpot coefficient. */
FUNDEM_MATH_HD inline Real contactDampingCoefficient(Real dissipation, Real dampingMass, Real stiffness) noexcept
{
    return dissipation > 0.0 && dampingMass > 0.0 && stiffness > 0.0 ? 2.0 * dissipation * math::detail::sqrt(dampingMass * stiffness) : 0.0;
}

namespace contact_detail
{

// Explicit rounding keeps the near-parallel branch identical across host and CUDA builds.
FUNDEM_MATH_HD inline Real fused(Real left, Real right, Real addend) noexcept
{
#if defined(__CUDA_ARCH__)
    return ::fma(left, right, addend);
#else
    return std::fma(left, right, addend);
#endif
}

FUNDEM_MATH_HD inline Real dotRounded(const Vec3& first, const Vec3& second) noexcept
{
    return fused(first.x, second.x, fused(first.y, second.y, first.z * second.z));
}

FUNDEM_MATH_HD inline Vec3 crossRounded(const Vec3& first, const Vec3& second) noexcept
{
    return {fused(first.y, second.z, -first.z * second.y),
            fused(first.z, second.x, -first.x * second.z),
            fused(first.x, second.y, -first.y * second.x)};
}

FUNDEM_MATH_HD inline Vec3 addScaled(const Vec3& base, const Vec3& increment, Real factor) noexcept
{
    return {fused(factor, increment.x, base.x), fused(factor, increment.y, base.y), fused(factor, increment.z, base.z)};
}

FUNDEM_MATH_HD inline Vec3 scaleByPowerOfTwo(const Vec3& value, int exponent) noexcept
{
    return {::ldexp(value.x, exponent), ::ldexp(value.y, exponent), ::ldexp(value.z, exponent)};
}

/** Returns the total force at the first admissible intersection with the Coulomb circle. */
FUNDEM_MATH_HD inline Vec3 limitDamping(const Vec3& elasticForce, const Vec3& dampingVelocity, Real dampingCoefficient, Real frictionLimit) noexcept
{
    const Vec3 trialForce = addScaled(elasticForce, dampingVelocity, dampingCoefficient);
    if (math::norm(trialForce) <= frictionLimit)
        return trialForce;

    const Vec3 direction = math::normalizedOrZero(dampingVelocity, 0.0);
    const Vec3 scaledElastic = elasticForce / frictionLimit;
    const Real alongDamping = math::dot(scaledElastic, direction);
    const Real radialGap = math::detail::max(0.0, 1.0 - math::normSquared(scaledElastic));
    const Real root = math::detail::sqrt(alongDamping * alongDamping + radialGap);
    const Real distance = alongDamping > 0.0 ? radialGap / (root + alongDamping) : root - alongDamping;
    return frictionLimit * (scaledElastic + distance * direction);
}

/** Integrates an already oriented spring, scaling an overflowing trial before applying the finite force limit. */
FUNDEM_MATH_HD inline Vec3 integrateSpring(Vec3& deformation, const Vec3& velocity, Real stiffness,
                                           Real dampingCoefficient, Real timeStep, Real frictionLimit) noexcept
{
    if (frictionLimit <= 0.0)
    {
        deformation = Vec3::zero();
        return Vec3::zero();
    }

    Vec3 elasticForce{};
    if (stiffness > 0.0)
    {
        const Vec3 trialDeformation = addScaled(deformation, velocity, timeStep);
        Vec3 directionSource = trialDeformation;
        if (math::isFinite(trialDeformation))
        {
            elasticForce = -stiffness * trialDeformation;
        }
        else
        {
            // Scale the entire sum by the same exact power of two to retain its direction.
            int timeStepExponent, stiffnessExponent;
            ::frexp(timeStep, &timeStepExponent);
            const int shift = (timeStepExponent > 0 ? timeStepExponent : 0) + 1;
            directionSource = addScaled(scaleByPowerOfTwo(deformation, -shift), velocity, ::ldexp(timeStep, -shift));
            const Real stiffnessFraction = ::frexp(-stiffness, &stiffnessExponent);
            elasticForce = scaleByPowerOfTwo(stiffnessFraction * directionSource, stiffnessExponent + shift);
        }
        deformation = trialDeformation;
        if (math::norm(elasticForce) > frictionLimit)
        {
            elasticForce = -frictionLimit * math::normalizedOrZero(directionSource, 0.0);
            deformation = -elasticForce / stiffness;
        }
    }
    else
    {
        deformation = Vec3::zero();
    }
    return dampingCoefficient == 0.0 ? elasticForce : limitDamping(elasticForce, -velocity, dampingCoefficient, frictionLimit);
}

} // namespace contact_detail

/** Adds the admissible fraction of damping to an elastic force already inside the Coulomb disk. */
FUNDEM_MATH_HD inline Vec3 limitDampingWithinCoulombDisk(const Vec3& elasticForce, const Vec3& dampingForce, Real frictionLimit) noexcept
{
    if (frictionLimit <= 0.0)
        return Vec3::zero();
    return contact_detail::limitDamping(elasticForce, dampingForce, 1.0, frictionLimit);
}

/** Transfers a spring to the new contact tangent plane while preserving its stored length. */
FUNDEM_MATH_HD inline Vec3 transportTangentialSpring(const Vec3& deformation, const Vec3& contactNormal) noexcept
{
    const Real scale = math::detail::maxAbs(deformation.x, deformation.y, deformation.z);
    if (scale == 0.0)
    {
        return deformation;
    }

    const Vec3 scaledDeformation = deformation / scale;
    const Real normalComponent = contact_detail::dotRounded(scaledDeformation, contactNormal);
    if (normalComponent == 0.0)
        return deformation;

    Vec3 tangentDirection = contact_detail::crossRounded(contactNormal, contact_detail::crossRounded(scaledDeformation, contactNormal));
    Real directionSquared = contact_detail::dotRounded(tangentDirection, tangentDirection);
    if (directionSquared <= math::defaultToleranceSquared)
    {
        // A spring parallel to the new normal does not select a tangent direction.
        const Vec3 referenceAxis = math::detail::abs(contactNormal.x) < math::detail::abs(contactNormal.y) ? Vec3::unitX() : Vec3::unitY();
        tangentDirection = contact_detail::crossRounded(referenceAxis, contactNormal);
        if (normalComponent < 0.0)
            tangentDirection = -tangentDirection;
        directionSquared = contact_detail::dotRounded(tangentDirection, tangentDirection);
    }
    tangentDirection /= math::detail::sqrt(directionSquared);
    return (math::detail::sqrt(contact_detail::dotRounded(scaledDeformation, scaledDeformation)) * tangentDirection) * scale;
}

/** Integrates a tangential spring, performs Coulomb radial return, and adds admissible damping. */
FUNDEM_MATH_HD inline Vec3 integrateTangentialSpringForce(Vec3& springDeformation,
                                                          const Vec3& springVelocity,
                                                          const Vec3& contactNormal,
                                                          Real absoluteNormalForce,
                                                          Real frictionCoefficient,
                                                          Real stiffness,
                                                          Real dampingCoefficient,
                                                          Real timeStep) noexcept
{
    const Real frictionLimit = frictionCoefficient * absoluteNormalForce;
    if (frictionLimit > 0.0 && stiffness > 0.0)
        springDeformation = transportTangentialSpring(springDeformation, contactNormal);
    return contact_detail::integrateSpring(springDeformation, springVelocity, stiffness, dampingCoefficient, timeStep, frictionLimit);
}

/** Integrates the normal-axis torsional spring subject to its friction limit. */
FUNDEM_MATH_HD inline Vec3 integrateTorsionalSpringForce(Vec3& springDeformation,
                                                         const Vec3& springVelocity,
                                                         const Vec3& contactNormal,
                                                         Real absoluteNormalForce,
                                                         Real frictionCoefficient,
                                                         Real stiffness,
                                                         Real dampingCoefficient,
                                                         Real timeStep) noexcept
{
    const Real frictionLimit = frictionCoefficient * absoluteNormalForce;
    springDeformation = math::dot(springDeformation, contactNormal) * contactNormal;
    const Vec3 axialVelocity = math::dot(springVelocity, contactNormal) * contactNormal;
    return contact_detail::integrateSpring(springDeformation, axialVelocity, stiffness, dampingCoefficient, timeStep, frictionLimit);
}

/** Computes signed normal and sliding force using caller-supplied damping; the reported normal magnitude remains nonnegative. */
FUNDEM_MATH_HD inline Vec3 calculateLinearContactForce(Real& normalForceMagnitude,
                                                       Vec3& slidingSpringDeformation,
                                                       const Vec3& relativeVelocity,
                                                       const Vec3& contactNormal,
                                                       Real overlap,
                                                       Real timeStep,
                                                       Real normalStiffness,
                                                       Real slidingStiffness,
                                                       Real slidingFrictionCoefficient,
                                                       Real normalDampingCoefficient,
                                                       Real slidingDampingCoefficient) noexcept
{
    normalForceMagnitude = 0.0;
    if (overlap <= 0.0)
    {
        slidingSpringDeformation = Vec3::zero();
        return Vec3::zero();
    }

    const Real normalVelocity = math::dot(relativeVelocity, contactNormal);
    const Vec3 normalRelativeVelocity = normalVelocity * contactNormal;
    const Real trialNormalForceMagnitude = normalStiffness * overlap - normalDampingCoefficient * normalVelocity;
    // Normal-force truncation is intentionally disabled; retain the original line for an explicit future restoration.
    // normalForceMagnitude = trialNormalForceMagnitude > 0.0 ? trialNormalForceMagnitude : 0.0;
    // Preserve the absolute-magnitude contract for friction, rotational resistance, and output, independently of the force direction.
    normalForceMagnitude = math::detail::abs(trialNormalForceMagnitude);

    const Vec3 slidingForce = integrateTangentialSpringForce(slidingSpringDeformation,
                                                             relativeVelocity - normalRelativeVelocity,
                                                             contactNormal,
                                                             normalForceMagnitude,
                                                             slidingFrictionCoefficient,
                                                             slidingStiffness,
                                                             slidingDampingCoefficient,
                                                             timeStep);
    return trialNormalForceMagnitude * contactNormal + slidingForce;
}

/** Computes rolling and torsional resistance torque using caller-supplied damping while updating both histories. */
FUNDEM_MATH_HD inline Vec3 calculateSphereRotationalContactTorque(Vec3& rollingSpringDeformation,
                                                                  Vec3& torsionalSpringDeformation,
                                                                  const Vec3& relativeAngularVelocity,
                                                                  const Vec3& contactNormal,
                                                                  Real timeStep,
                                                                  Real rollingStiffness,
                                                                  Real torsionalStiffness,
                                                                  Real rollingFrictionCoefficient,
                                                                  Real torsionalFrictionCoefficient,
                                                                  Real rollingDampingCoefficient,
                                                                  Real torsionalDampingCoefficient,
                                                                  Real effectiveRadius,
                                                                  Real absoluteNormalForce) noexcept
{
    const Vec3 rollingRelativeVelocity = -effectiveRadius * math::cross(contactNormal, relativeAngularVelocity);
    const Vec3 rollingForce = integrateTangentialSpringForce(rollingSpringDeformation,
                                                             rollingRelativeVelocity,
                                                             contactNormal,
                                                             absoluteNormalForce,
                                                             rollingFrictionCoefficient,
                                                             rollingStiffness,
                                                             rollingDampingCoefficient,
                                                             timeStep);

    const Real effectiveDiameter = 2.0 * effectiveRadius;
    const Vec3 torsionalRelativeVelocity = effectiveDiameter * math::dot(contactNormal, relativeAngularVelocity) * contactNormal;
    const Vec3 torsionalForce = integrateTorsionalSpringForce(torsionalSpringDeformation,
                                                              torsionalRelativeVelocity,
                                                              contactNormal,
                                                              absoluteNormalForce,
                                                              torsionalFrictionCoefficient,
                                                              torsionalStiffness,
                                                              torsionalDampingCoefficient,
                                                              timeStep);
    return effectiveRadius * math::cross(contactNormal, rollingForce) + effectiveDiameter * torsionalForce;
}

} // namespace fundem::execution
