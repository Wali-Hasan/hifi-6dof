# Quaternions are SVector{4} with the scalar first. q_ab maps vectors from frame b to frame a.
# Euler angles are 3-2-1 (yaw, pitch, roll) in radians.
export qmul, qconj, qrot, qmat, qnormalize, euler_to_q, q_to_euler

const Vec3 = SVector{3,Float64}
const Mat3 = SMatrix{3,3,Float64,9}
const Quat = SVector{4,Float64}

@inline qmul(a, b) = SVector(
    a[1]*b[1] - a[2]*b[2] - a[3]*b[3] - a[4]*b[4],
    a[1]*b[2] + a[2]*b[1] + a[3]*b[4] - a[4]*b[3],
    a[1]*b[3] - a[2]*b[4] + a[3]*b[1] + a[4]*b[2],
    a[1]*b[4] + a[2]*b[3] - a[3]*b[2] + a[4]*b[1])

@inline qconj(q) = SVector(q[1], -q[2], -q[3], -q[4])
@inline qnormalize(q) = q / sqrt(q[1]^2 + q[2]^2 + q[3]^2 + q[4]^2)

"Rotation matrix for q_ab, so v_a = qmat(q_ab) * v_b."
@inline function qmat(q)
    w, x, y, z = q
    SMatrix{3,3}(
        1 - 2(y^2 + z^2), 2(x*y + w*z),     2(x*z - w*y),
        2(x*y - w*z),     1 - 2(x^2 + z^2), 2(y*z + w*x),
        2(x*z + w*y),     2(y*z - w*x),     1 - 2(x^2 + y^2))
end

@inline qrot(q, v) = qmat(q) * v

"Quaternion q_nb (body to NED) from roll, pitch, yaw."
@inline function euler_to_q(roll, pitch, yaw)
    sr, cr = sincos(roll / 2); sp, cp = sincos(pitch / 2); sy, cy = sincos(yaw / 2)
    SVector(cr*cp*cy + sr*sp*sy, sr*cp*cy - cr*sp*sy, cr*sp*cy + sr*cp*sy, cr*cp*sy - sr*sp*cy)
end

"Roll, pitch, yaw from the body to NED quaternion."
@inline function q_to_euler(q)
    R = qmat(q)
    SVector(atan(R[3,2], R[3,3]), -asin(clamp(R[3,1], -1.0, 1.0)), atan(R[2,1], R[1,1]))
end
