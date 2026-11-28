#include "rigidBody.h"

#include "execution/motionIntegration.h"

namespace fundem
{

void rigidBody::updatePositionAndOrientation(Real timeStep) noexcept
{
    if (!isInContainer())
    {
        return;
    }
    pointMass::updatePosition(timeStep);
    execution::integrateQuaternion(orientation_, angularVelocity_, timeStep);
}

void rigidBody::updateVelocityAndAngularVelocity(const Vec3& gravity, Real timeStep) noexcept
{
    updateVelocityAndAngularVelocity(force(), torque_, gravity, timeStep);
}

void rigidBody::updateVelocityAndAngularVelocity(const Vec3& force, const Vec3& torque, const Vec3& gravity, Real timeStep) noexcept
{
    if (!isInContainer() || inverseMass() == 0.0)
    {
        return;
    }

    Vec3 nextVelocity = velocity();
    execution::integrateVelocity(nextVelocity, force, inverseMass(), gravity, timeStep);
    setVelocity(nextVelocity);
    execution::integrateAngularVelocity(angularVelocity_, torque, orientation_, inertiaTensor_, inverseInertiaTensor_, timeStep);
}

} // namespace fundem
