#pragma once

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "qaik/qaik.hpp"

namespace qaik {

using Matrix6 = Eigen::Matrix<double, 6, 6>;

struct SpectralResult {
    bool valid = false;
    double spectralRadius = std::numeric_limits<double>::infinity();
    double jvpCond = std::numeric_limits<double>::infinity();
    double jwwCond = std::numeric_limits<double>::infinity();
};

namespace detail {

inline Pose modifiedDhTransform(double alphaPrev, double aPrev, double d, double theta) noexcept {
    const double ct = std::cos(theta), st = std::sin(theta);
    const double ca = std::cos(alphaPrev), sa = std::sin(alphaPrev);
    Pose T;
    T << ct,      -st,       0.0,  aPrev,
         st * ca,  ct * ca, -sa,  -d * sa,
         st * sa,  ct * sa,  ca,   d * ca,
         0.0,      0.0,      0.0,  1.0;
    return T;
}

} // namespace detail

// Computes the exact 6x6 end-effector origin geometric Jacobian J(q) = [J_v; J_w]
// directly from the Modified DH chain (Table 1 of the paper), without external dependencies.
//   J_v = dP/dq (3x6, column 6 identically zero)
//   J_w = angular velocity Jacobian (3x6)
inline Matrix6 endEffectorOriginJacobian(const Joint& q,
    const RobotParams& params = RobotParams::sonyNominal()) noexcept {
    const double halfPi = 0.5 * kPi;
    const std::array<double, 6> alphaPrev{0.0, -halfPi, 0.0, -halfPi, halfPi, halfPi};
    const std::array<double, 6> aPrev{0.0, 0.0, params.a2, 0.0, 0.0, params.a5};
    const std::array<double, 6> d{0.0, 0.0, 0.0, params.d4, 0.0, 0.0};

    std::array<Eigen::Vector3d, 6> origins;
    std::array<Eigen::Vector3d, 6> zAxes;
    Pose T = Pose::Identity();
    for (int i = 0; i < 6; ++i) {
        T = T * detail::modifiedDhTransform(alphaPrev[i], aPrev[i], d[i], q(i));
        origins[i] = T.topRightCorner<3, 1>();
        zAxes[i] = T.block<3, 1>(0, 2);
    }

    const Eigen::Vector3d pe = origins[5];
    Matrix6 J;
    for (int i = 0; i < 6; ++i) {
        J.block<3, 1>(0, i) = zAxes[i].cross(pe - origins[i]); // J_v
        J.block<3, 1>(3, i) = zAxes[i];                        // J_w
    }
    return J;
}

// Computes the local QAIK iteration matrix M(q*) = J_ww^{-1} J_wp J_vp^{-1} J_vw
// and its spectral radius rho(M(q*)) = max_i |lambda_i(M(q*))| (Theorem 1).
// Because column 3 of J_vw vanishes identically, one eigenvalue is always 0 and
// the coupled iteration acts strictly on the 2D wrist subspace (theta4, theta5).
inline SpectralResult computeSpectralRadius(const Joint& q,
    const RobotParams& params = RobotParams::sonyNominal()) noexcept {
    SpectralResult res;
    const Matrix6 J = endEffectorOriginJacobian(q, params);
    const Eigen::Matrix3d Jvp = J.block<3, 3>(0, 0);
    const Eigen::Matrix3d Jvw = J.block<3, 3>(0, 3);
    const Eigen::Matrix3d Jwp = J.block<3, 3>(3, 0);
    const Eigen::Matrix3d Jww = J.block<3, 3>(3, 3);

    const Eigen::JacobiSVD<Eigen::Matrix3d> svdVp(Jvp);
    const Eigen::JacobiSVD<Eigen::Matrix3d> svdWw(Jww);
    const double sMinVp = svdVp.singularValues()(2);
    const double sMinWw = svdWw.singularValues()(2);
    if (sMinVp < 1e-13 || sMinWw < 1e-13) {
        return res;
    }
    res.jvpCond = svdVp.singularValues()(0) / sMinVp;
    res.jwwCond = svdWw.singularValues()(0) / sMinWw;

    const Eigen::Matrix3d X = Jvp.fullPivLu().solve(Jvw);
    const Eigen::Matrix3d M = Jww.fullPivLu().solve(Jwp * X);
    if (!M.allFinite()) return res;

    const Eigen::EigenSolver<Eigen::Matrix3d> eig(M, false);
    if (eig.info() != Eigen::Success) return res;

    double rho = 0.0;
    const auto vals = eig.eigenvalues();
    for (int i = 0; i < 3; ++i) {
        rho = (std::max)(rho, std::abs(vals(i)));
    }
    res.spectralRadius = rho;
    res.valid = std::isfinite(rho);
    return res;
}

} // namespace qaik
