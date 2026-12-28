#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace qaik {

constexpr double kPi = 3.14159265358979323846;
constexpr double kWristSingularityEps = 1e-13;
constexpr double kTheta2NormEps2 = 1e-30;
constexpr double kShoulderDenomEps = 1e-15;

using Joint = Eigen::Matrix<double, 6, 1>;
using Pose = Eigen::Matrix4d;

// Nominal geometric parameters (in meters) for a 6-DOF offset-wrist robot
// following the Modified DH convention in Table 1 of the paper:
//   i | alpha_{i-1} | a_{i-1} | d_i | theta_i
//   1 |     0       |   0     |  0  | theta_1
//   2 |   -pi/2     |   0     |  0  | theta_2
//   3 |     0       |  a2     |  0  | theta_3
//   4 |   -pi/2     |   0     | d4  | theta_4
//   5 |   +pi/2     |   0     |  0  | theta_5
//   6 |   +pi/2     |  a5     |  0  | theta_6
struct RobotParams {
    double a2 = 0.241; // Link length a2 (m)
    double d4 = 0.257; // Link offset d4 (m)
    double a5 = 0.005; // Non-spherical wrist offset a5 (m)

    static constexpr RobotParams sonyNominal() noexcept {
        return RobotParams{0.241, 0.257, 0.005};
    }
};

enum class DiscStrategy {
    // Clamp negative radicand to 0 and continue (refusing early convergence on a clamped step).
    ClampToZero,
    // Immediately mark the branch infeasible on a negative radicand.
    RejectNegative
};

struct SolverOptions {
    int maxIterations = 20;
    double positionTolM = 1e-12;
    double rotationTolRad = 1e-12;
    double stepTolRad = 1e-12; // Used only by joint-step stopping variants
    DiscStrategy discStrategy = DiscStrategy::ClampToZero;
};

struct GuardCounters {
    std::int64_t disc1Negative = 0;
    std::int64_t disc3Negative = 0;
    std::int64_t wristSingular = 0;
    std::int64_t theta2Degenerate = 0;

    void merge(const GuardCounters& other) noexcept {
        disc1Negative += other.disc1Negative;
        disc3Negative += other.disc3Negative;
        wristSingular += other.wristSingular;
        theta2Degenerate += other.theta2Degenerate;
    }
};

struct PoseError {
    double positionM = std::numeric_limits<double>::infinity();
    double rotationRad = std::numeric_limits<double>::infinity();

    bool finite() const noexcept {
        return std::isfinite(positionM) && std::isfinite(rotationRad);
    }

    bool passes(double posTolM = 1e-12, double rotTolRad = 1e-12) const noexcept {
        return finite() && positionM <= posTolM && rotationRad <= rotTolRad;
    }

    double poseNorm6D() const noexcept {
        return finite() ? std::hypot(positionM, rotationRad)
                        : std::numeric_limits<double>::infinity();
    }
};

struct SolveResult {
    Joint q = Joint::Constant(std::numeric_limits<double>::quiet_NaN());
    int branchIndex = -1;
    int iterations = 0;
    bool internalConverged = false;
    bool poseConverged = false;
    PoseError finalError;
};

// ============================================================================
// Angle & Kinematics Utilities
// ============================================================================
inline double wrapToPi(double x) noexcept {
    x = std::fmod(x + kPi, 2.0 * kPi);
    if (x < 0.0) x += 2.0 * kPi;
    return x - kPi;
}

inline double wrapPlusPi(double x) noexcept {
    x = wrapToPi(x) + kPi;
    if (x > kPi) x -= 2.0 * kPi;
    else if (x < -kPi) x += 2.0 * kPi;
    return x;
}

inline double clampUnit(double v) noexcept {
    return (std::max)(-1.0, (std::min)(1.0, v));
}

inline Joint wrapJoint6(Joint q) noexcept {
    for (int j = 0; j < 6; ++j) q(j) = wrapToPi(q(j));
    return q;
}

// Closed-form forward kinematics T_end(q) for the Modified DH model in Table 1.
inline Pose forwardKinematics(const Joint& q, const RobotParams& params) noexcept {
    const double s1 = std::sin(q(0)), c1 = std::cos(q(0));
    const double s2 = std::sin(q(1)), c2 = std::cos(q(1));
    const double s3 = std::sin(q(2)), c3 = std::cos(q(2));
    const double s4 = std::sin(q(3)), c4 = std::cos(q(3));
    const double s5 = std::sin(q(4)), c5 = std::cos(q(4));
    const double s6 = std::sin(q(5)), c6 = std::cos(q(5));

    const double s23 = s2 * c3 + c2 * s3;
    const double c23 = c2 * c3 - s2 * s3;

    const double C1 = c1 * s23;
    const double C2 = s1 * s23;

    const double A1 = s1 * s4 + c1 * c4 * c23;
    const double A2 = s1 * c4 - c1 * s4 * c23;
    const double B1 = c1 * s4 - s1 * c4 * c23;
    const double B2 = c1 * c4 + s1 * s4 * c23;
    const double Zterm = s5 * c23 + c4 * c5 * s23;

    const double nx = c6 * (c5 * A1 - s5 * C1) - s6 * A2;
    const double ox = -c6 * A2 - s6 * (c5 * A1 - s5 * C1);
    const double ax = s5 * A1 + c5 * C1;

    const double ny = s6 * B2 - c6 * (c5 * B1 + s5 * C2);
    const double oy = c6 * B2 + s6 * (c5 * B1 + s5 * C2);
    const double ay = c5 * C2 - s5 * B1;

    const double nz = -c6 * Zterm - s4 * s6 * s23;
    const double oz = s6 * Zterm - c6 * s4 * s23;
    const double az = c5 * c23 - c4 * s5 * s23;

    const double px = params.a5 * (c5 * A1 - s5 * C1) - params.d4 * C1 + params.a2 * c1 * c2;
    const double py = params.a2 * c2 * s1 - params.d4 * C2 - params.a5 * (c5 * B1 + s5 * C2);
    const double pz = -params.d4 * c23 - params.a2 * s2 - params.a5 * Zterm;

    Pose T;
    T(0, 0) = nx; T(0, 1) = ox; T(0, 2) = ax; T(0, 3) = px;
    T(1, 0) = ny; T(1, 1) = oy; T(1, 2) = ay; T(1, 3) = py;
    T(2, 0) = nz; T(2, 1) = oz; T(2, 2) = az; T(2, 3) = pz;
    T(3, 0) = 0.0; T(3, 1) = 0.0; T(3, 2) = 0.0; T(3, 3) = 1.0;
    return T;
}

// Unified external dual-pose residual metric:
//   ||dp||_2 = ||P(q) - P_d||_2
//   dtheta   = atan2(||vee(R_rel - R_rel^T)||_2, tr(R_rel) - 1),  R_rel = R_d^T R(q)
// Accurate down to machine precision (~1e-16 rad) without acos precision loss near 0.
inline PoseError measurePoseError(const Pose& actual, const Pose& target) noexcept {
    if (!actual.allFinite() || !target.allFinite()) return {};
    const Eigen::Matrix3d rel = target.topLeftCorner<3, 3>().transpose() * actual.topLeftCorner<3, 3>();
    const Eigen::Vector3d skew(
        rel(2, 1) - rel(1, 2),
        rel(0, 2) - rel(2, 0),
        rel(1, 0) - rel(0, 1));
    return {
        (actual.topRightCorner<3, 1>() - target.topRightCorner<3, 1>()).norm(),
        std::atan2(skew.norm(), rel.trace() - 1.0)
    };
}

// External forward-kinematics verification (run outside solver timing in benchmarks).
inline void verifyPose(SolveResult& result, const Pose& target, const RobotParams& params,
    double posTolM = 1e-12, double rotTolRad = 1e-12) noexcept {
    if (!result.q.allFinite()) {
        result.finalError = {};
        result.poseConverged = false;
        return;
    }
    result.finalError = measurePoseError(forwardKinematics(result.q, params), target);
    result.poseConverged = result.finalError.passes(posTolM, rotTolRad);
}

// ============================================================================
// Internal Building Blocks (Analytical IK_P, IK_R, and Trig-Free Algebraic Map)
// ============================================================================
namespace detail {

enum class StepStatus { Pending, Converged, Invalid };

struct ArmStep {
    Eigen::Vector3d q123;
    bool valid = true;
    bool clamped = false;
};

// Closed-form positioning subproblem IK_P (theta1, theta2, theta3) given (theta4, theta5).
// branchPairIdx in {0, 1, 2, 3}:
//   0: (+sqrt(disc1), +sqrt(disc3))
//   1: (+sqrt(disc1), -sqrt(disc3))
//   2: (-sqrt(disc1), +sqrt(disc3))
//   3: (-sqrt(disc1), -sqrt(disc3))
inline ArmStep ikPosition(int branchPairIdx, double t4, double t5, const Pose& T,
    const RobotParams& params, DiscStrategy strategy, GuardCounters* counters = nullptr) noexcept {
    ArmStep out;
    const double px = T(0, 3), py = T(1, 3), pz = T(2, 3);
    const double s4 = std::sin(t4), c4 = std::cos(t4);
    const double s5 = std::sin(t5), c5 = std::cos(t5);

    const double sign1 = (branchPairIdx < 2) ? 1.0 : -1.0;
    const double sign3 = (branchPairIdx % 2 == 0) ? 1.0 : -1.0;

    // 1) theta1 from px*s1 - py*c1 = -a5*c5*s4
    const double term = params.a5 * c5 * s4;
    const double disc1 = px * px + py * py - term * term;
    double sqrtDisc1 = 0.0;
    if (disc1 < 0.0) {
        if (counters) ++counters->disc1Negative;
        if (strategy == DiscStrategy::RejectNegative) {
            out.valid = false;
            out.q123.setConstant(std::numeric_limits<double>::quiet_NaN());
            return out;
        }
        out.clamped = true;
    } else {
        sqrtDisc1 = std::sqrt(disc1);
    }
    const double t1 = std::atan2(py, px) - std::atan2(-term, sign1 * sqrtDisc1);

    // 2) theta3
    const double c1 = std::cos(t1), s1 = std::sin(t1);
    const double B = c1 * px + s1 * py;
    const double A = pz;

    const double a5_c4_c5 = params.a5 * c4 * c5;
    const double d4_plus_a5s5 = params.d4 + params.a5 * s5;
    const double alpha3 = 2.0 * params.a2 * a5_c4_c5;
    const double beta3 = 2.0 * params.a2 * d4_plus_a5s5;
    const double gamma3 = B * B + A * A - a5_c4_c5 * a5_c4_c5 - d4_plus_a5s5 * d4_plus_a5s5 - params.a2 * params.a2;

    const double disc3 = alpha3 * alpha3 + beta3 * beta3 - gamma3 * gamma3;
    double sqrtDisc3 = 0.0;
    if (disc3 < 0.0) {
        if (counters) ++counters->disc3Negative;
        if (strategy == DiscStrategy::RejectNegative) {
            out.valid = false;
            out.q123.setConstant(std::numeric_limits<double>::quiet_NaN());
            return out;
        }
        out.clamped = true;
    } else {
        sqrtDisc3 = std::sqrt(disc3);
    }
    const double t3 = std::atan2(alpha3, beta3) - std::atan2(gamma3, sign3 * sqrtDisc3);

    // 3) theta2 (singularity-free 2x2 linear system)
    const double s3 = std::sin(t3), c3 = std::cos(t3);
    const double D = -a5_c4_c5 * s3 - d4_plus_a5s5 * c3;
    const double E = params.a5 * (s3 * s5 - c3 * c4 * c5) - params.a2 + params.d4 * s3;
    if (D * D + E * E < kTheta2NormEps2) {
        if (counters) ++counters->theta2Degenerate;
        out.valid = false;
        out.q123.setConstant(std::numeric_limits<double>::quiet_NaN());
        return out;
    }
    const double t2 = std::atan2(B * D + A * E, A * D - B * E);

    out.q123 << t1, t2, t3;
    out.valid = out.q123.allFinite();
    return out;
}

// Closed-form orientation subproblem IK_R (theta4, theta5, theta6) given (theta1, theta2, theta3).
// Includes division-free theta6 update valid at and near wrist singularities (sin(theta5) -> 0).
inline Eigen::Vector3d ikOrientation(int wristSignIdx, double t1, double t2, double t3,
    const Pose& T, double prevT4, GuardCounters* counters = nullptr) noexcept {
    const double r00 = T(0, 0), r02 = T(0, 2);
    const double r10 = T(1, 0), r12 = T(1, 2);
    const double r20 = T(2, 0), r22 = T(2, 2);

    const double s1 = std::sin(t1), c1 = std::cos(t1);
    const double t23 = t2 + t3;
    const double s23 = std::sin(t23), c23 = std::cos(t23);

    const double K = c1 * r02 + s1 * r12;
    const double c5 = clampUnit(s23 * K + c23 * r22);
    const double s5c4 = c23 * K - s23 * r22;
    const double s5s4 = s1 * r02 - c1 * r12;
    const double s5Mag = std::hypot(s5c4, s5s4);
    const double t5Mag = std::atan2(s5Mag, c5);
    const double t5 = (wristSignIdx == 0) ? t5Mag : -t5Mag;
    const double s5 = (wristSignIdx == 0) ? s5Mag : -s5Mag;

    double t4;
    if (s5Mag < kWristSingularityEps) {
        if (counters) ++counters->wristSingular;
        t4 = wrapToPi(prevT4);
    } else {
        const double invS5 = 1.0 / s5;
        t4 = std::atan2(s5s4 * invS5, s5c4 * invS5);
    }

    const double c4 = std::cos(t4), s4 = std::sin(t4);
    const double r11p = c1 * c23 * r00 + s1 * c23 * r10 - s23 * r20;
    const double r21p = c1 * s23 * r00 + s1 * s23 * r10 + c23 * r20;
    const double r31p = -s1 * r00 + c1 * r10;
    const double s6 = s4 * r11p + c4 * r31p;
    const double c6 = c5 * (c4 * r11p - s4 * r31p) - s5 * r21p;
    const double t6 = std::atan2(s6, c6);
    return Eigen::Vector3d(t4, t5, t6);
}

inline void ikOrientationPair(double t1, double t2, double t3, const Pose& T,
    double prevT4, Eigen::Vector3d& sol1, Eigen::Vector3d& sol2,
    GuardCounters* counters = nullptr) noexcept {
    const double r00 = T(0, 0), r02 = T(0, 2);
    const double r10 = T(1, 0), r12 = T(1, 2);
    const double r20 = T(2, 0), r22 = T(2, 2);

    const double s1 = std::sin(t1), c1 = std::cos(t1);
    const double t23 = t2 + t3;
    const double s23 = std::sin(t23), c23 = std::cos(t23);

    const double K = c1 * r02 + s1 * r12;
    const double c5 = clampUnit(s23 * K + c23 * r22);
    const double s5c4 = c23 * K - s23 * r22;
    const double s5s4 = s1 * r02 - c1 * r12;
    const double s5Mag = std::hypot(s5c4, s5s4);
    const double t5 = std::atan2(s5Mag, c5);

    double t4;
    if (s5Mag < kWristSingularityEps) {
        if (counters) ++counters->wristSingular;
        t4 = wrapToPi(prevT4);
    } else {
        const double invS5 = 1.0 / s5Mag;
        t4 = std::atan2(s5s4 * invS5, s5c4 * invS5);
    }

    const double c4 = std::cos(t4), s4 = std::sin(t4);
    const double r11p = c1 * c23 * r00 + s1 * c23 * r10 - s23 * r20;
    const double r21p = c1 * s23 * r00 + s1 * s23 * r10 + c23 * r20;
    const double r31p = -s1 * r00 + c1 * r10;
    const double s6 = s4 * r11p + c4 * r31p;
    const double c6 = c5 * (c4 * r11p - s4 * r31p) - s5Mag * r21p;
    const double t6 = std::atan2(s6, c6);
    sol1 << t4, t5, t6;
    sol2 << wrapPlusPi(t4), -t5, wrapPlusPi(t6);
}

struct TargetCache {
    double px, py, pz;
    double rxy2, rxy, invRxy2, invRxy;
    double r00, r01, r02;
    double r10, r11, r12;
    double r20, r21, r22;

    explicit TargetCache(const Pose& T) noexcept
        : px(T(0, 3)), py(T(1, 3)), pz(T(2, 3)),
          rxy2(px * px + py * py),
          rxy(std::sqrt(rxy2)),
          invRxy2(rxy2 > 1e-30 ? 1.0 / rxy2 : 0.0),
          invRxy(rxy > 1e-15 ? 1.0 / rxy : 0.0),
          r00(T(0, 0)), r01(T(0, 1)), r02(T(0, 2)),
          r10(T(1, 0)), r11(T(1, 1)), r12(T(1, 2)),
          r20(T(2, 0)), r21(T(2, 1)), r22(T(2, 2)) {}
};

struct TrigState {
    double c1 = 1.0, s1 = 0.0;
    double c2 = 1.0, s2 = 0.0;
    double c3 = 1.0, s3 = 0.0;
    double c4 = 1.0, s4 = 0.0;
    double c5 = 1.0, s5 = 0.0;
    double c23 = 1.0, s23 = 0.0;
    double s5Mag = 0.0;
    bool valid = false;
};

struct ArmTrigStep {
    double c1 = 1.0, s1 = 0.0;
    double c2 = 1.0, s2 = 0.0;
    double c3 = 1.0, s3 = 0.0;
    double c23 = 1.0, s23 = 0.0;
    bool valid = true;
    bool clamped = false;
};

// Algebraic (trig-free) IK_P update operating directly on unit-circle pairs (c_j, s_j).
inline ArmTrigStep ikPositionTrig(int pairIdx, double c4, double s4, double c5, double s5,
    const TargetCache& tc, const RobotParams& params,
    DiscStrategy strategy, GuardCounters* counters = nullptr) noexcept {
    ArmTrigStep out;
    const double sign1 = (pairIdx < 2) ? 1.0 : -1.0;
    const double sign3 = (pairIdx % 2 == 0) ? 1.0 : -1.0;

    // 1) (c1, s1)
    const double term = params.a5 * c5 * s4;
    const double disc1 = tc.rxy2 - term * term;
    if (tc.rxy2 <= 1e-30) {
        const double t1 = (disc1 < 0.0)
            ? (std::atan2(tc.py, tc.px) - std::atan2(-term, 0.0))
            : (std::atan2(tc.py, tc.px) - std::atan2(-term, sign1 * std::sqrt(disc1)));
        if (disc1 < 0.0) {
            if (counters) ++counters->disc1Negative;
            if (strategy == DiscStrategy::RejectNegative) { out.valid = false; return out; }
            out.clamped = true;
        }
        out.c1 = std::cos(t1);
        out.s1 = std::sin(t1);
    } else if (disc1 < 0.0) {
        if (counters) ++counters->disc1Negative;
        if (strategy == DiscStrategy::RejectNegative) { out.valid = false; return out; }
        out.clamped = true;
        const double sb = (term >= 0.0) ? -1.0 : 1.0;
        out.c1 = (tc.py * tc.invRxy) * sb;
        out.s1 = -(tc.px * tc.invRxy) * sb;
    } else {
        const double sd1 = sign1 * std::sqrt(disc1);
        out.c1 = (tc.px * sd1 - tc.py * term) * tc.invRxy2;
        out.s1 = (tc.py * sd1 + tc.px * term) * tc.invRxy2;
    }

    // 2) (c3, s3)
    const double B = out.c1 * tc.px + out.s1 * tc.py;
    const double A = tc.pz;
    const double a5_c4_c5 = params.a5 * c4 * c5;
    const double d4_plus_a5s5 = params.d4 + params.a5 * s5;
    const double alpha3 = 2.0 * params.a2 * a5_c4_c5;
    const double beta3 = 2.0 * params.a2 * d4_plus_a5s5;
    const double r3sq = alpha3 * alpha3 + beta3 * beta3;
    if (r3sq < kTheta2NormEps2) {
        out.valid = false;
        return out;
    }
    const double gamma3 = B * B + A * A - a5_c4_c5 * a5_c4_c5 - d4_plus_a5s5 * d4_plus_a5s5 - params.a2 * params.a2;
    const double disc3 = r3sq - gamma3 * gamma3;
    if (disc3 < 0.0) {
        if (counters) ++counters->disc3Negative;
        if (strategy == DiscStrategy::RejectNegative) { out.valid = false; return out; }
        out.clamped = true;
        const double invR3 = 1.0 / std::sqrt(r3sq);
        const double sb = (gamma3 >= 0.0) ? 1.0 : -1.0;
        out.c3 = (alpha3 * invR3) * sb;
        out.s3 = -(beta3 * invR3) * sb;
    } else {
        const double sd3 = sign3 * std::sqrt(disc3);
        const double invR3sq = 1.0 / r3sq;
        out.c3 = (beta3 * sd3 + alpha3 * gamma3) * invR3sq;
        out.s3 = (alpha3 * sd3 - beta3 * gamma3) * invR3sq;
    }

    // 3) (c2, s2) and (c23, s23)
    const double D = -a5_c4_c5 * out.s3 - d4_plus_a5s5 * out.c3;
    const double E = params.a5 * (out.s3 * s5 - out.c3 * c4 * c5) - params.a2 + params.d4 * out.s3;
    const double y2 = B * D + A * E;
    const double x2 = A * D - B * E;
    const double r2sq = y2 * y2 + x2 * x2;
    if (D * D + E * E < kTheta2NormEps2 || r2sq < kTheta2NormEps2) {
        if (counters) ++counters->theta2Degenerate;
        out.valid = false;
        return out;
    }
    const double invR2 = 1.0 / std::sqrt(r2sq);
    out.s2 = y2 * invR2;
    out.c2 = x2 * invR2;
    out.s23 = out.s2 * out.c3 + out.c2 * out.s3;
    out.c23 = out.c2 * out.c3 - out.s2 * out.s3;
    out.valid = std::isfinite(out.c2) && std::isfinite(out.s2);
    return out;
}

// Algebraic (trig-free) IK_R update for (c4, s4, c5, s5).
inline void ikOrientationTrig(int wristSignIdx, const ArmTrigStep& arm, const TargetCache& tc,
    double prevC4, double prevS4, TrigState& dst, GuardCounters* counters = nullptr) noexcept {
    dst.c1 = arm.c1; dst.s1 = arm.s1;
    dst.c2 = arm.c2; dst.s2 = arm.s2;
    dst.c3 = arm.c3; dst.s3 = arm.s3;
    dst.c23 = arm.c23; dst.s23 = arm.s23;

    const double K = arm.c1 * tc.r02 + arm.s1 * tc.r12;
    const double c5 = clampUnit(arm.s23 * K + arm.c23 * tc.r22);
    const double s5c4 = arm.c23 * K - arm.s23 * tc.r22;
    const double s5s4 = arm.s1 * tc.r02 - arm.c1 * tc.r12;
    const double s5Mag = std::sqrt(s5c4 * s5c4 + s5s4 * s5s4);
    const double s5 = (wristSignIdx == 0) ? s5Mag : -s5Mag;

    dst.c5 = c5;
    dst.s5 = s5;
    dst.s5Mag = s5Mag;

    if (s5Mag < kWristSingularityEps) {
        if (counters) ++counters->wristSingular;
        dst.c4 = prevC4;
        dst.s4 = prevS4;
    } else {
        const double invS5 = 1.0 / s5;
        dst.c4 = s5c4 * invS5;
        dst.s4 = s5s4 * invS5;
    }
    dst.valid = std::isfinite(dst.c4) && std::isfinite(dst.s4) &&
                std::isfinite(dst.c5) && std::isfinite(dst.s5);
}

// Recovers joint angles (theta1..theta6) via atan2 once at solver exit.
inline Joint recoverJointsFromTrig(const TrigState& st, const TargetCache& tc) noexcept {
    if (!st.valid) return Joint::Constant(std::numeric_limits<double>::quiet_NaN());
    const double t1 = std::atan2(st.s1, st.c1);
    const double t2 = std::atan2(st.s2, st.c2);
    const double t3 = std::atan2(st.s3, st.c3);
    const double t4 = std::atan2(st.s4, st.c4);
    const double t5 = std::atan2(st.s5, st.c5);

    const double r11p = st.c1 * st.c23 * tc.r00 + st.s1 * st.c23 * tc.r10 - st.s23 * tc.r20;
    const double r21p = st.c1 * st.s23 * tc.r00 + st.s1 * st.s23 * tc.r10 + st.c23 * tc.r20;
    const double r31p = -st.s1 * tc.r00 + st.c1 * tc.r10;
    const double s6 = st.s4 * r11p + st.c4 * r31p;
    const double c6 = st.c5 * (st.c4 * r11p - st.s4 * r31p) - st.s5 * r21p;
    const double t6 = std::atan2(s6, c6);

    Joint q;
    q << t1, t2, t3, t4, t5, t6;
    return q;
}

// Inline zero-trig FK position squared error ||P(q) - P_d||^2 using cached (c_j, s_j).
inline double positionErrorSquaredFromTrig(const TrigState& st, const TargetCache& tc,
    const RobotParams& params) noexcept {
    const double C1 = st.c1 * st.s23;
    const double C2 = st.s1 * st.s23;
    const double A1 = st.s1 * st.s4 + st.c1 * st.c4 * st.c23;
    const double B1 = st.c1 * st.s4 - st.s1 * st.c4 * st.c23;
    const double Zterm = st.s5 * st.c23 + st.c4 * st.c5 * st.s23;

    const double px = params.a5 * (st.c5 * A1 - st.s5 * C1) - params.d4 * C1 + params.a2 * st.c1 * st.c2;
    const double py = params.a2 * st.c2 * st.s1 - params.d4 * C2 - params.a5 * (st.c5 * B1 + st.s5 * C2);
    const double pz = -params.d4 * st.c23 - params.a2 * st.s2 - params.a5 * Zterm;

    const double dx = px - tc.px;
    const double dy = py - tc.py;
    const double dz = pz - tc.pz;
    return dx * dx + dy * dy + dz * dz;
}

struct BranchState {
    Joint q;
    int stoppedAt = 0;
};

struct Anderson2DBranch {
    TrigState state;
    double x4 = 0.0, x5 = 0.0;
    double prevG4 = 0.0, prevG5 = 0.0;
    double prevF4 = 0.0, prevF5 = 0.0;
    double prevFNormSq = std::numeric_limits<double>::infinity();
    bool hasPrev = false;

    double df4[2] = {0.0, 0.0}, df5[2] = {0.0, 0.0};
    double dg4[2] = {0.0, 0.0}, dg5[2] = {0.0, 0.0};
    int histCount = 0;
    int stoppedAt = 0;

    void resetHistory() noexcept {
        hasPrev = false;
        histCount = 0;
        prevFNormSq = std::numeric_limits<double>::infinity();
    }
};

inline StepStatus advanceBranchAngle(Joint& q, int branchIdx, const Pose& T,
    const RobotParams& params, double stepTolSquared,
    DiscStrategy strategy, GuardCounters* counters = nullptr) noexcept {
    const ArmStep arm = ikPosition(branchIdx / 2, q(3), q(4), T, params, strategy, counters);
    if (!arm.valid) return StepStatus::Invalid;

    const Eigen::Vector3d wrist = ikOrientation(branchIdx % 2, arm.q123(0), arm.q123(1), arm.q123(2),
        T, q(3), counters);
    if (!wrist.allFinite()) return StepStatus::Invalid;

    Joint next;
    next << arm.q123, wrist;

    double squaredStep = 0.0;
    for (int j = 0; j < 6; ++j) {
        const double d = wrapToPi(next(j) - q(j));
        squaredStep += d * d;
    }
    if (!std::isfinite(squaredStep)) return StepStatus::Invalid;

    q = next;
    if (!arm.clamped && squaredStep <= stepTolSquared) return StepStatus::Converged;
    return StepStatus::Pending;
}

inline void initializeEightBranchesAngle(const Pose& T, const Joint& initial,
    const RobotParams& params, DiscStrategy strategy,
    std::array<BranchState, 8>& branches, int& activeCount,
    GuardCounters* counters = nullptr) noexcept {
    activeCount = 0;
    for (int pair = 0; pair < 4; ++pair) {
        const ArmStep arm = ikPosition(pair, initial(3), initial(4), T, params, strategy, counters);
        if (!arm.valid) {
            branches[2 * pair].q.setConstant(std::numeric_limits<double>::quiet_NaN());
            branches[2 * pair].stoppedAt = -1;
            branches[2 * pair + 1].q.setConstant(std::numeric_limits<double>::quiet_NaN());
            branches[2 * pair + 1].stoppedAt = -1;
            continue;
        }
        Eigen::Vector3d w1, w2;
        ikOrientationPair(arm.q123(0), arm.q123(1), arm.q123(2), T, initial(3), w1, w2, counters);
        branches[2 * pair].q << arm.q123, w1;
        branches[2 * pair].stoppedAt = branches[2 * pair].q.allFinite() ? 0 : -1;
        branches[2 * pair + 1].q << arm.q123, w2;
        branches[2 * pair + 1].stoppedAt = branches[2 * pair + 1].q.allFinite() ? 0 : -1;
        if (branches[2 * pair].stoppedAt == 0) ++activeCount;
        if (branches[2 * pair + 1].stoppedAt == 0) ++activeCount;
    }
}

inline int selectNearestBranchAngle(const std::array<BranchState, 8>& branches,
    const Joint& reference) noexcept {
    int bestIdx = -1;
    double bestDistSq = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 8; ++i) {
        if (branches[i].stoppedAt != 0 || !branches[i].q.allFinite()) continue;
        double dSq = 0.0;
        for (int j = 0; j < 6; ++j) {
            const double d = wrapToPi(branches[i].q(j) - reference(j));
            dSq += d * d;
        }
        if (dSq < bestDistSq) {
            bestDistSq = dSq;
            bestIdx = i;
        }
    }
    return bestIdx;
}

} // namespace detail

// ============================================================================
// Simplified Spherical-Wrist Cold-Start Initialization (a5 = 0)
// ============================================================================
inline Eigen::Matrix<double, 8, 6> solveSimplifiedSphericalIK(const Pose& T,
    const RobotParams& params, bool* wasClamped = nullptr) noexcept {
    const double px = T(0, 3), py = T(1, 3), pz = T(2, 3);
    const double rawK = (px * px + py * py + pz * pz - params.d4 * params.d4 - params.a2 * params.a2) /
                        (-2.0 * params.d4 * params.a2);
    bool clamped = std::abs(rawK) > 1.0;
    const double k = clampUnit(rawK);
    const double c3 = std::sqrt((std::max)(0.0, 1.0 - k * k));

    Eigen::Matrix<double, 8, 6> solutions;
    for (int pair = 0; pair < 4; ++pair) {
        const double t3 = std::atan2(k, (pair % 2 == 0) ? c3 : -c3);
        const double alpha2 = params.d4 * std::sin(t3) - params.a2;
        const double beta2 = -params.d4 * std::cos(t3);
        const double rad2 = alpha2 * alpha2 + beta2 * beta2 - pz * pz;
        if (rad2 < 0.0) clamped = true;
        const double root2 = std::sqrt((std::max)(0.0, rad2));
        const double t2 = std::atan2(pz, (pair < 2) ? -root2 : root2) - std::atan2(beta2, alpha2);

        double denom = params.d4 * std::sin(t2 + t3) - params.a2 * std::cos(t2);
        if (std::abs(denom) < kShoulderDenomEps) {
            denom = (denom >= 0.0) ? kShoulderDenomEps : -kShoulderDenomEps;
        }
        const double t1 = std::atan2(-py / denom, -px / denom);

        Eigen::Vector3d w1, w2;
        detail::ikOrientationPair(t1, t2, t3, T, 0.0, w1, w2, nullptr);

        Joint q1, q2;
        q1 << wrapToPi(t1), wrapToPi(t2), wrapToPi(t3), wrapToPi(w1(0)), wrapToPi(w1(1)), wrapToPi(w1(2));
        q2 << wrapToPi(t1), wrapToPi(t2), wrapToPi(t3), wrapToPi(w2(0)), wrapToPi(w2(1)), wrapToPi(w2(2));
        solutions.row(2 * pair) = q1.transpose();
        solutions.row(2 * pair + 1) = q2.transpose();
    }
    if (wasClamped) *wasClamped = clamped;
    return solutions;
}

inline Joint closestSimplifiedInitial(const Pose& T, const Joint& reference,
    const RobotParams& params, bool* wasClamped = nullptr) noexcept {
    const auto candidates = solveSimplifiedSphericalIK(T, params, wasClamped);
    double bestCost = std::numeric_limits<double>::infinity();
    Joint best = Joint::Zero();
    for (int i = 0; i < 8; ++i) {
        const Joint c = candidates.row(i).transpose();
        if (!c.allFinite()) continue;
        double cost = 0.0;
        for (int j = 0; j < 6; ++j) {
            const double d = wrapToPi(c(j) - reference(j));
            cost += d * d;
        }
        if (cost < bestCost) {
            bestCost = cost;
            best = c;
        }
    }
    return best;
}

// ============================================================================
// Public Solver 1: QAIK (Unaccelerated Quasi-Analytical Inverse Kinematics)
// - Alternates closed-form IK_P and IK_R using trig-free algebraic state updates.
// - Checks exact inline FK position residual ||P(q) - P_d||_2 <= 0.9 * positionTolM.
// - Tries the branch closest to `initial` first, with automatic 8-branch fallback.
// Note: Call verifyPose() after solving to compute external FK dual-pose error.
// ============================================================================
inline SolveResult solveQAIK(const Pose& target, const Joint& initial,
    const RobotParams& params = RobotParams::sonyNominal(),
    const SolverOptions& options = {},
    GuardCounters* counters = nullptr) noexcept {
    const detail::TargetCache tc(target);
    const double cInit[5] = {
        std::cos(initial(0)), std::cos(initial(1)), std::cos(initial(2)),
        std::cos(initial(3)), std::cos(initial(4))
    };
    const double sInit[5] = {
        std::sin(initial(0)), std::sin(initial(1)), std::sin(initial(2)),
        std::sin(initial(3)), std::sin(initial(4))
    };

    std::array<detail::TrigState, 8> branches;
    std::array<int, 8> stoppedAt{};
    int active = 0;
    int primaryIdx = -1;
    double bestDistSq = std::numeric_limits<double>::infinity();

    for (int pair = 0; pair < 4; ++pair) {
        const detail::ArmTrigStep arm = detail::ikPositionTrig(pair, cInit[3], sInit[3], cInit[4], sInit[4],
            tc, params, options.discStrategy, counters);
        if (!arm.valid) {
            stoppedAt[2 * pair] = -1;
            stoppedAt[2 * pair + 1] = -1;
            continue;
        }
        const double K = arm.c1 * tc.r02 + arm.s1 * tc.r12;
        const double c5 = clampUnit(arm.s23 * K + arm.c23 * tc.r22);
        const double s5c4 = arm.c23 * K - arm.s23 * tc.r22;
        const double s5s4 = arm.s1 * tc.r02 - arm.c1 * tc.r12;
        const double s5Mag = std::sqrt(s5c4 * s5c4 + s5s4 * s5s4);

        double c4_0, s4_0, c4_1, s4_1;
        if (s5Mag < kWristSingularityEps) {
            if (counters) ++counters->wristSingular;
            c4_0 = cInit[3];  s4_0 = sInit[3];
            c4_1 = -cInit[3]; s4_1 = -sInit[3];
        } else {
            const double invS5 = 1.0 / s5Mag;
            c4_0 = s5c4 * invS5;  s4_0 = s5s4 * invS5;
            c4_1 = -c4_0;         s4_1 = -s4_0;
        }

        const double armDistSq =
            (arm.c1 - cInit[0]) * (arm.c1 - cInit[0]) + (arm.s1 - sInit[0]) * (arm.s1 - sInit[0]) +
            (arm.c2 - cInit[1]) * (arm.c2 - cInit[1]) + (arm.s2 - sInit[1]) * (arm.s2 - sInit[1]) +
            (arm.c3 - cInit[2]) * (arm.c3 - cInit[2]) + (arm.s3 - sInit[2]) * (arm.s3 - sInit[2]);

        for (int w = 0; w < 2; ++w) {
            const int idx = 2 * pair + w;
            auto& b = branches[idx];
            b.c1 = arm.c1; b.s1 = arm.s1;
            b.c2 = arm.c2; b.s2 = arm.s2;
            b.c3 = arm.c3; b.s3 = arm.s3;
            b.c23 = arm.c23; b.s23 = arm.s23;
            b.c4 = (w == 0) ? c4_0 : c4_1;
            b.s4 = (w == 0) ? s4_0 : s4_1;
            b.c5 = c5;
            b.s5 = (w == 0) ? s5Mag : -s5Mag;
            b.s5Mag = s5Mag;
            b.valid = std::isfinite(b.c4) && std::isfinite(b.s4) &&
                      std::isfinite(b.c5) && std::isfinite(b.s5);
            if (!b.valid) {
                stoppedAt[idx] = -1;
                continue;
            }
            ++active;
            const double dSq = armDistSq +
                (b.c4 - cInit[3]) * (b.c4 - cInit[3]) + (b.s4 - sInit[3]) * (b.s4 - sInit[3]) +
                (b.c5 - cInit[4]) * (b.c5 - cInit[4]) + (b.s5 - sInit[4]) * (b.s5 - sInit[4]);
            if (dSq < bestDistSq) {
                bestDistSq = dSq;
                primaryIdx = idx;
            }
        }
    }

    SolveResult out;
    if (primaryIdx < 0) return out;

    const double posTolSq = (0.9 * options.positionTolM) * (0.9 * options.positionTolM);

    auto stepInline = [&](detail::TrigState& st, int idx, double& outPosErrSq) -> detail::StepStatus {
        const detail::ArmTrigStep arm = detail::ikPositionTrig(idx / 2, st.c4, st.s4, st.c5, st.s5,
            tc, params, options.discStrategy, counters);
        if (!arm.valid) return detail::StepStatus::Invalid;
        detail::TrigState next;
        detail::ikOrientationTrig(idx % 2, arm, tc, st.c4, st.s4, next, counters);
        if (!next.valid) return detail::StepStatus::Invalid;
        st = next;
        outPosErrSq = detail::positionErrorSquaredFromTrig(st, tc, params);
        if (!std::isfinite(outPosErrSq)) return detail::StepStatus::Invalid;
        if (!arm.clamped && outPosErrSq <= posTolSq) return detail::StepStatus::Converged;
        return detail::StepStatus::Pending;
    };

    // Phase 1: Primary branch first
    double bestPrimaryErrSq = std::numeric_limits<double>::infinity();
    int primaryStallCount = 0;
    int phase1Steps = 0;
    for (int step = 1; step <= options.maxIterations; ++step) {
        double errSq = std::numeric_limits<double>::infinity();
        const detail::StepStatus st = stepInline(branches[primaryIdx], primaryIdx, errSq);
        phase1Steps = step;
        if (st == detail::StepStatus::Converged) {
            out.q = detail::recoverJointsFromTrig(branches[primaryIdx], tc);
            out.branchIndex = primaryIdx;
            out.iterations = step;
            out.internalConverged = true;
            return out;
        }
        if (st == detail::StepStatus::Invalid) {
            stoppedAt[primaryIdx] = step;
            --active;
            break;
        }
        if (errSq < 0.99 * bestPrimaryErrSq) {
            bestPrimaryErrSq = errSq;
            primaryStallCount = 0;
        } else if (step >= 2) {
            if (++primaryStallCount >= 4) break;
        }
    }

    // Phase 2: 8-branch fallback
    for (int round = 1; round <= options.maxIterations && active > 0; ++round) {
        for (int idx = 0; idx < 8; ++idx) {
            if (stoppedAt[idx] != 0) continue;
            if (idx == primaryIdx && phase1Steps + round > options.maxIterations) {
                stoppedAt[idx] = options.maxIterations;
                --active;
                continue;
            }
            double errSq = 0.0;
            const detail::StepStatus st = stepInline(branches[idx], idx, errSq);
            if (st == detail::StepStatus::Converged) {
                out.q = detail::recoverJointsFromTrig(branches[idx], tc);
                out.branchIndex = idx;
                out.iterations = (idx == primaryIdx) ? (phase1Steps + round) : round;
                out.internalConverged = true;
                return out;
            }
            if (st == detail::StepStatus::Invalid) {
                stoppedAt[idx] = round;
                --active;
            }
        }
    }

    out.q = detail::recoverJointsFromTrig(branches[primaryIdx], tc);
    out.branchIndex = primaryIdx;
    out.iterations = options.maxIterations;
    out.internalConverged = false;
    return out;
}

// ============================================================================
// Public Solver 2: QAIK-AA (2D Anderson-Accelerated QAIK on (theta4, theta5))
// - Strictly one analytical map evaluation per iteration.
// - Applies depth-2 Anderson acceleration (AA(2)) via a closed-form 2x2 Cramer
//   solve with automatic fallback to AA(1) and residual-growth safeguarding.
// - Overcomes the rho(M) >= 1 divergence barrier at large wrist offsets and
//   shoulder/compound singularities.
// Note: Call verifyPose() after solving to compute external FK dual-pose error.
// ============================================================================
inline SolveResult solveQAIK_AA(const Pose& target, const Joint& initial,
    const RobotParams& params = RobotParams::sonyNominal(),
    const SolverOptions& options = {},
    GuardCounters* counters = nullptr) noexcept {
    const detail::TargetCache tc(target);
    const double cInit[5] = {
        std::cos(initial(0)), std::cos(initial(1)), std::cos(initial(2)),
        std::cos(initial(3)), std::cos(initial(4))
    };
    const double sInit[5] = {
        std::sin(initial(0)), std::sin(initial(1)), std::sin(initial(2)),
        std::sin(initial(3)), std::sin(initial(4))
    };

    std::array<detail::Anderson2DBranch, 8> branches;
    int active = 0;
    int primaryIdx = -1;
    double bestDistSq = std::numeric_limits<double>::infinity();

    for (int pair = 0; pair < 4; ++pair) {
        const detail::ArmTrigStep arm = detail::ikPositionTrig(pair, cInit[3], sInit[3], cInit[4], sInit[4],
            tc, params, options.discStrategy, counters);
        if (!arm.valid) {
            branches[2 * pair].stoppedAt = -1;
            branches[2 * pair + 1].stoppedAt = -1;
            continue;
        }
        const double K = arm.c1 * tc.r02 + arm.s1 * tc.r12;
        const double c5 = clampUnit(arm.s23 * K + arm.c23 * tc.r22);
        const double s5c4 = arm.c23 * K - arm.s23 * tc.r22;
        const double s5s4 = arm.s1 * tc.r02 - arm.c1 * tc.r12;
        const double s5Mag = std::sqrt(s5c4 * s5c4 + s5s4 * s5s4);

        double c4_0, s4_0, c4_1, s4_1;
        if (s5Mag < kWristSingularityEps) {
            if (counters) ++counters->wristSingular;
            c4_0 = cInit[3];  s4_0 = sInit[3];
            c4_1 = -cInit[3]; s4_1 = -sInit[3];
        } else {
            const double invS5 = 1.0 / s5Mag;
            c4_0 = s5c4 * invS5;  s4_0 = s5s4 * invS5;
            c4_1 = -c4_0;         s4_1 = -s4_0;
        }

        const double armDistSq =
            (arm.c1 - cInit[0]) * (arm.c1 - cInit[0]) + (arm.s1 - sInit[0]) * (arm.s1 - sInit[0]) +
            (arm.c2 - cInit[1]) * (arm.c2 - cInit[1]) + (arm.s2 - sInit[1]) * (arm.s2 - sInit[1]) +
            (arm.c3 - cInit[2]) * (arm.c3 - cInit[2]) + (arm.s3 - sInit[2]) * (arm.s3 - sInit[2]);

        for (int w = 0; w < 2; ++w) {
            const int idx = 2 * pair + w;
            auto& b = branches[idx];
            auto& st = b.state;
            st.c1 = arm.c1; st.s1 = arm.s1;
            st.c2 = arm.c2; st.s2 = arm.s2;
            st.c3 = arm.c3; st.s3 = arm.s3;
            st.c23 = arm.c23; st.s23 = arm.s23;
            st.c4 = (w == 0) ? c4_0 : c4_1;
            st.s4 = (w == 0) ? s4_0 : s4_1;
            st.c5 = c5;
            st.s5 = (w == 0) ? s5Mag : -s5Mag;
            st.s5Mag = s5Mag;
            st.valid = std::isfinite(st.c4) && std::isfinite(st.s4) &&
                       std::isfinite(st.c5) && std::isfinite(st.s5);
            if (!st.valid) {
                b.stoppedAt = -1;
                continue;
            }
            b.x4 = std::atan2(st.s4, st.c4);
            b.x5 = std::atan2(st.s5, st.c5);
            ++active;
            const double dSq = armDistSq +
                (st.c4 - cInit[3]) * (st.c4 - cInit[3]) + (st.s4 - sInit[3]) * (st.s4 - sInit[3]) +
                (st.c5 - cInit[4]) * (st.c5 - cInit[4]) + (st.s5 - sInit[4]) * (st.s5 - sInit[4]);
            if (dSq < bestDistSq) {
                bestDistSq = dSq;
                primaryIdx = idx;
            }
        }
    }

    SolveResult out;
    if (primaryIdx < 0) return out;

    const double posTolSq = (0.9 * options.positionTolM) * (0.9 * options.positionTolM);

    auto stepAnderson = [&](detail::Anderson2DBranch& b, int idx, double& outPosErrSq) -> detail::StepStatus {
        const detail::ArmTrigStep arm = detail::ikPositionTrig(idx / 2, b.state.c4, b.state.s4,
            b.state.c5, b.state.s5, tc, params, options.discStrategy, counters);
        if (!arm.valid) return detail::StepStatus::Invalid;

        detail::TrigState next;
        detail::ikOrientationTrig(idx % 2, arm, tc, b.state.c4, b.state.s4, next, counters);
        if (!next.valid) return detail::StepStatus::Invalid;

        outPosErrSq = detail::positionErrorSquaredFromTrig(next, tc, params);
        if (!std::isfinite(outPosErrSq)) return detail::StepStatus::Invalid;
        if (!arm.clamped && outPosErrSq <= posTolSq) {
            b.state = next;
            return detail::StepStatus::Converged;
        }

        const double g4 = std::atan2(next.s4, next.c4);
        const double g5 = std::atan2(next.s5, next.c5);
        const double f4 = wrapToPi(g4 - b.x4);
        const double f5 = wrapToPi(g5 - b.x5);
        const double fNormSq = f4 * f4 + f5 * f5;

        if (arm.clamped || next.s5Mag < kWristSingularityEps ||
            (b.hasPrev && fNormSq > 9.0 * b.prevFNormSq)) {
            b.resetHistory();
            b.state = next;
            b.x4 = g4;
            b.x5 = g5;
            b.prevG4 = g4;
            b.prevG5 = g5;
            b.prevF4 = f4;
            b.prevF5 = f5;
            b.prevFNormSq = fNormSq;
            b.hasPrev = true;
            return detail::StepStatus::Pending;
        }

        if (b.hasPrev) {
            const double curDf4 = f4 - b.prevF4;
            const double curDf5 = f5 - b.prevF5;
            const double curDg4 = wrapToPi(g4 - b.prevG4);
            const double curDg5 = wrapToPi(g5 - b.prevG5);
            const double df0Sq = curDf4 * curDf4 + curDf5 * curDf5;

            if (df0Sq > 1e-30) {
                if (b.histCount >= 1) {
                    b.df4[1] = b.df4[0]; b.df5[1] = b.df5[0];
                    b.dg4[1] = b.dg4[0]; b.dg5[1] = b.dg5[0];
                    b.histCount = 2;
                } else {
                    b.histCount = 1;
                }
                b.df4[0] = curDf4; b.df5[0] = curDf5;
                b.dg4[0] = curDg4; b.dg5[0] = curDg5;

                double corr4 = 0.0, corr5 = 0.0;
                bool extrapolated = false;

                if (b.histCount == 2) {
                    const double det = b.df4[0] * b.df5[1] - b.df5[0] * b.df4[1];
                    const double df1Sq = b.df4[1] * b.df4[1] + b.df5[1] * b.df5[1];
                    if (det * det > 1e-12 * df0Sq * df1Sq) {
                        const double invDet = 1.0 / det;
                        const double gam0 = (f4 * b.df5[1] - f5 * b.df4[1]) * invDet;
                        const double gam1 = (b.df4[0] * f5 - b.df5[0] * f4) * invDet;
                        if (std::isfinite(gam0) && std::isfinite(gam1) &&
                            std::abs(gam0) + std::abs(gam1) <= 15.0) {
                            corr4 = -(gam0 * b.dg4[0] + gam1 * b.dg4[1]);
                            corr5 = -(gam0 * b.dg5[0] + gam1 * b.dg5[1]);
                            extrapolated = true;
                        }
                    }
                }
                if (!extrapolated) {
                    const double gam0 = (f4 * b.df4[0] + f5 * b.df5[0]) / df0Sq;
                    if (std::isfinite(gam0) && std::abs(gam0) <= 10.0) {
                        corr4 = -gam0 * b.dg4[0];
                        corr5 = -gam0 * b.dg5[0];
                        extrapolated = true;
                    }
                }

                const double corrSq = corr4 * corr4 + corr5 * corr5;
                if (extrapolated && corrSq > 0.0 && corrSq <= 0.6 * 0.6) {
                    const double next4 = wrapToPi(g4 + corr4);
                    const double next5 = wrapToPi(g5 + corr5);
                    b.prevG4 = g4; b.prevG5 = g5;
                    b.prevF4 = f4; b.prevF5 = f5;
                    b.prevFNormSq = fNormSq;
                    b.x4 = next4;
                    b.x5 = next5;
                    b.state = next;
                    b.state.c4 = std::cos(next4);
                    b.state.s4 = std::sin(next4);
                    b.state.c5 = std::cos(next5);
                    b.state.s5 = std::sin(next5);
                    return detail::StepStatus::Pending;
                }
            }
        }

        b.prevG4 = g4; b.prevG5 = g5;
        b.prevF4 = f4; b.prevF5 = f5;
        b.prevFNormSq = fNormSq;
        b.hasPrev = true;
        b.x4 = g4;
        b.x5 = g5;
        b.state = next;
        return detail::StepStatus::Pending;
    };

    // Phase 1: Primary branch first
    double bestPrimaryErrSq = std::numeric_limits<double>::infinity();
    int primaryStallCount = 0;
    int phase1Steps = 0;
    for (int step = 1; step <= options.maxIterations; ++step) {
        double errSq = std::numeric_limits<double>::infinity();
        const detail::StepStatus st = stepAnderson(branches[primaryIdx], primaryIdx, errSq);
        phase1Steps = step;
        if (st == detail::StepStatus::Converged) {
            out.q = detail::recoverJointsFromTrig(branches[primaryIdx].state, tc);
            out.branchIndex = primaryIdx;
            out.iterations = step;
            out.internalConverged = true;
            return out;
        }
        if (st == detail::StepStatus::Invalid) {
            branches[primaryIdx].stoppedAt = step;
            --active;
            break;
        }
        if (errSq < 0.99 * bestPrimaryErrSq) {
            bestPrimaryErrSq = errSq;
            primaryStallCount = 0;
        } else if (step >= 3) {
            if (++primaryStallCount >= 5) break;
        }
    }

    // Phase 2: 8-branch fallback with 2D Anderson acceleration
    for (int round = 1; round <= options.maxIterations && active > 0; ++round) {
        for (int idx = 0; idx < 8; ++idx) {
            auto& b = branches[idx];
            if (b.stoppedAt != 0) continue;
            if (idx == primaryIdx && phase1Steps + round > options.maxIterations) {
                b.stoppedAt = options.maxIterations;
                --active;
                continue;
            }
            double errSq = 0.0;
            const detail::StepStatus st = stepAnderson(b, idx, errSq);
            if (st == detail::StepStatus::Converged) {
                out.q = detail::recoverJointsFromTrig(b.state, tc);
                out.branchIndex = idx;
                out.iterations = (idx == primaryIdx) ? (phase1Steps + round) : round;
                out.internalConverged = true;
                return out;
            }
            if (st == detail::StepStatus::Invalid) {
                b.stoppedAt = round;
                --active;
            }
        }
    }

    out.q = detail::recoverJointsFromTrig(branches[primaryIdx].state, tc);
    out.branchIndex = primaryIdx;
    out.iterations = options.maxIterations;
    out.internalConverged = false;
    return out;
}

// ============================================================================
// Optional Single-Branch QAIK (tracks the branch nearest to `branchReference`)
// Useful for validating the local spectral-radius condition rho(M(q*)) < 1.
// ============================================================================
inline SolveResult solveQAIK_SingleBranch(const Pose& target, const Joint& initial,
    const Joint& branchReference,
    const RobotParams& params = RobotParams::sonyNominal(),
    const SolverOptions& options = {},
    GuardCounters* counters = nullptr) noexcept {
    std::array<detail::BranchState, 8> branches;
    int active = 0;
    detail::initializeEightBranchesAngle(target, initial, params, options.discStrategy,
        branches, active, counters);
    const int idx = detail::selectNearestBranchAngle(branches, branchReference);
    SolveResult out;
    if (idx < 0) return out;

    Joint q = branches[idx].q;
    const double stepTolSq = options.stepTolRad * options.stepTolRad;
    for (int iter = 1; iter <= options.maxIterations; ++iter) {
        const detail::StepStatus st = detail::advanceBranchAngle(q, idx, target, params,
            stepTolSq, options.discStrategy, counters);
        if (st == detail::StepStatus::Converged) {
            out.q = wrapJoint6(q);
            out.branchIndex = idx;
            out.iterations = iter;
            out.internalConverged = true;
            return out;
        }
        if (st == detail::StepStatus::Invalid) {
            out.q = wrapJoint6(q);
            out.branchIndex = idx;
            out.iterations = iter;
            out.internalConverged = false;
            return out;
        }
    }
    out.q = wrapJoint6(q);
    out.branchIndex = idx;
    out.iterations = options.maxIterations;
    out.internalConverged = false;
    return out;
}

} // namespace qaik
