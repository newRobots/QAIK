#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>

#include "qaik/qaik.hpp"
#include "qaik/spectral_analysis.hpp"

int main() {
    const qaik::RobotParams params = qaik::RobotParams::sonyNominal();
    qaik::SolverOptions options;
    options.maxIterations = 20;
    options.positionTolM = 1e-12;
    options.rotationTolRad = 1e-12;

    // 1. Construct a reachable target pose from a known joint configuration.
    qaik::Joint qTarget;
    qTarget << 0.45, -0.62, 0.85, -1.10, 0.72, 1.35;
    const qaik::Pose Ttarget = qaik::forwardKinematics(qTarget, params);

    // 2. Generate a perturbed initial guess (mean absolute joint error = 0.5 rad).
    std::mt19937 rng(20250102);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    qaik::Joint r;
    for (int j = 0; j < 6; ++j) r(j) = dist(rng);
    const double sigmaRad = 0.5;
    const qaik::Joint qInit = qTarget + (6.0 * sigmaRad / r.cwiseAbs().sum()) * r;

    // 3. Solve with QAIK and QAIK-AA.
    const auto t0 = std::chrono::steady_clock::now();
    qaik::SolveResult resQaik = qaik::solveQAIK(Ttarget, qInit, params, options);
    const auto t1 = std::chrono::steady_clock::now();
    qaik::SolveResult resQaikAA = qaik::solveQAIK_AA(Ttarget, qInit, params, options);
    const auto t2 = std::chrono::steady_clock::now();

    // 4. Unified external FK dual-pose verification (outside solver timing).
    qaik::verifyPose(resQaik, Ttarget, params, options.positionTolM, options.rotationTolRad);
    qaik::verifyPose(resQaikAA, Ttarget, params, options.positionTolM, options.rotationTolRad);

    // 5. Theoretical local spectral radius rho(M(q*)) at the target configuration.
    const qaik::SpectralResult spec = qaik::computeSpectralRadius(qTarget, params);

    const double usQaik = std::chrono::duration<double, std::micro>(t1 - t0).count();
    const double usQaikAA = std::chrono::duration<double, std::micro>(t2 - t1).count();

    std::cout << "=== QAIK / QAIK-AA Quick-Start Demo ===\n";
    std::cout << "Robot parameters (m): a2=" << params.a2
              << ", d4=" << params.d4 << ", a5=" << params.a5 << "\n";
    std::cout << "Theoretical local spectral radius rho(M(q*)): "
              << std::fixed << std::setprecision(5) << spec.spectralRadius << "\n\n";

    auto printResult = [](const char* name, const qaik::SolveResult& res, double elapsedUs) {
        std::cout << "[" << name << "]\n"
                  << "  Converged      : " << (res.poseConverged ? "YES" : "NO") << "\n"
                  << "  Iterations     : " << res.iterations << "\n"
                  << "  Selected branch: " << res.branchIndex << "\n"
                  << "  Position error : " << std::scientific << std::setprecision(3)
                  << res.finalError.positionM << " m\n"
                  << "  Rotation error : " << res.finalError.rotationRad << " rad\n"
                  << "  Single-call    : " << std::fixed << std::setprecision(2)
                  << elapsedUs << " us\n"
                  << "  Solution q(rad): " << std::setprecision(6) << res.q.transpose() << "\n\n";
    };

    printResult("QAIK", resQaik, usQaik);
    printResult("QAIK-AA", resQaikAA, usQaikAA);
    return (resQaik.poseConverged && resQaikAA.poseConverged) ? 0 : 1;
}
