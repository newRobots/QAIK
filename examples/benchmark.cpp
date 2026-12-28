#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "qaik/qaik.hpp"
#include "qaik/spectral_analysis.hpp"

namespace {

qaik::Joint sampleUniformJoint(std::mt19937& rng) {
    std::uniform_real_distribution<double> dist(-qaik::kPi, qaik::kPi);
    qaik::Joint q;
    for (int j = 0; j < 6; ++j) q(j) = dist(rng);
    return q;
}

qaik::Joint samplePerturbed(const qaik::Joint& qStar, double sigmaRad, std::mt19937& rng) {
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    qaik::Joint r;
    double l1 = 0.0;
    do {
        l1 = 0.0;
        for (int j = 0; j < 6; ++j) {
            r(j) = dist(rng);
            l1 += std::abs(r(j));
        }
    } while (l1 < 1e-12);
    return qStar + (6.0 * sigmaRad / l1) * r;
}

struct Summary {
    double meanIter = 0.0;
    double meanTimeUs = 0.0;
    double nonConvPct = 0.0;
};

template <typename SolverFn>
Summary runBatch(const std::vector<qaik::Pose>& targets,
    const std::vector<qaik::Joint>& initials,
    const qaik::RobotParams& params,
    const qaik::SolverOptions& options,
    SolverFn&& solverFn) {
    const std::size_t n = targets.size();
    std::vector<qaik::SolveResult> results(n);

    const auto t0 = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < n; ++i) {
        results[i] = solverFn(targets[i], initials[i], params, options);
    }
    const auto t1 = std::chrono::steady_clock::now();

    std::size_t nonConv = 0;
    double iterSum = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        qaik::verifyPose(results[i], targets[i], params, options.positionTolM, options.rotationTolRad);
        iterSum += static_cast<double>(results[i].iterations);
        if (!results[i].poseConverged) ++nonConv;
    }

    const double totalUs = std::chrono::duration<double, std::micro>(t1 - t0).count();
    Summary s;
    s.meanIter = iterSum / static_cast<double>(n);
    s.meanTimeUs = totalUs / static_cast<double>(n);
    s.nonConvPct = 100.0 * static_cast<double>(nonConv) / static_cast<double>(n);
    return s;
}

} // namespace

int main(int argc, char** argv) {
    std::size_t nSamples = 10'000;
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--samples") {
            const long long v = std::atoll(argv[i + 1]);
            if (v > 0) nSamples = static_cast<std::size_t>(v);
        }
    }

    const qaik::RobotParams nominal = qaik::RobotParams::sonyNominal();
    qaik::SolverOptions opts;
    opts.maxIterations = 20;
    opts.positionTolM = 1e-12;
    opts.rotationTolRad = 1e-12;

    std::cout << "=== QAIK / QAIK-AA Synthetic Benchmark (N = " << nSamples << ") ===\n";
    std::cout << "Unified external FK verification: ||dp|| <= 1e-12 m and dtheta <= 1e-12 rad\n\n";

    // ------------------------------------------------------------------------
    // 1. Perturbation robustness sweep (Section 4.3 protocol)
    // ------------------------------------------------------------------------
    std::mt19937 targetRng(20250101);
    std::vector<qaik::Joint> qStars(nSamples);
    std::vector<qaik::Pose> targets(nSamples);
    for (std::size_t i = 0; i < nSamples; ++i) {
        qStars[i] = sampleUniformJoint(targetRng);
        targets[i] = qaik::forwardKinematics(qStars[i], nominal);
    }

    std::cout << "[1] Perturbation Robustness (nominal a5 = 5 mm, i_max = 20)\n";
    std::cout << std::left << std::setw(10) << "sigma"
              << std::setw(28) << "QAIK (iter / us / nc%)"
              << std::setw(28) << "QAIK-AA (iter / us / nc%)" << "\n";

    for (double sigma : {0.1, 0.5, 1.0}) {
        std::mt19937 noiseRng(20250102);
        std::vector<qaik::Joint> initials(nSamples);
        for (std::size_t i = 0; i < nSamples; ++i) {
            initials[i] = samplePerturbed(qStars[i], sigma, noiseRng);
        }

        const Summary sQaik = runBatch(targets, initials, nominal, opts,
            [](const qaik::Pose& T, const qaik::Joint& q0, const qaik::RobotParams& p, const qaik::SolverOptions& o) {
                return qaik::solveQAIK(T, q0, p, o);
            });
        const Summary sAA = runBatch(targets, initials, nominal, opts,
            [](const qaik::Pose& T, const qaik::Joint& q0, const qaik::RobotParams& p, const qaik::SolverOptions& o) {
                return qaik::solveQAIK_AA(T, q0, p, o);
            });

        std::cout << std::fixed << std::setprecision(1) << std::setw(10) << sigma
                  << std::setprecision(2)
                  << std::setw(6) << sQaik.meanIter << " / "
                  << std::setw(5) << sQaik.meanTimeUs << " / "
                  << std::setw(6) << sQaik.nonConvPct << "%    "
                  << std::setw(6) << sAA.meanIter << " / "
                  << std::setw(5) << sAA.meanTimeUs << " / "
                  << std::setw(6) << sAA.nonConvPct << "%\n";
    }

    // ------------------------------------------------------------------------
    // 2. Varying wrist offset a5/d4 + spectral radius check (Section 4.5)
    // ------------------------------------------------------------------------
    std::cout << "\n[2] Wrist-Offset Ratio a5/d4 Sweep & Local Spectral Radius (sigma = 0.1 rad, i_max = 100)\n";
    std::cout << std::left << std::setw(9) << "a5/d4"
              << std::setw(13) << "med rho(M)"
              << std::setw(15) << "Pr[rho>=1]%"
              << std::setw(24) << "QAIK (us / nc%)"
              << std::setw(24) << "QAIK-AA (us / nc%)" << "\n";

    qaik::SolverOptions opts100 = opts;
    opts100.maxIterations = 100;

    for (double ratio : {0.02, 0.10, 0.30, 0.50}) {
        qaik::RobotParams swept = nominal;
        swept.a5 = ratio * nominal.d4;

        std::mt19937 noiseRng(20250102);
        std::vector<qaik::Pose> sweptTargets(nSamples);
        std::vector<qaik::Joint> sweptInitials(nSamples);
        std::vector<double> rhos;
        rhos.reserve(nSamples);
        std::size_t unstableCount = 0;

        for (std::size_t i = 0; i < nSamples; ++i) {
            sweptTargets[i] = qaik::forwardKinematics(qStars[i], swept);
            sweptInitials[i] = samplePerturbed(qStars[i], 0.1, noiseRng);
            const auto sr = qaik::computeSpectralRadius(qStars[i], swept);
            if (sr.valid) {
                rhos.push_back(sr.spectralRadius);
                if (sr.spectralRadius >= 1.0) ++unstableCount;
            }
        }
        std::sort(rhos.begin(), rhos.end());
        const double medianRho = rhos.empty() ? 0.0 : rhos[rhos.size() / 2];
        const double unstablePct = rhos.empty() ? 0.0
            : (100.0 * static_cast<double>(unstableCount) / static_cast<double>(rhos.size()));

        const Summary sQaik = runBatch(sweptTargets, sweptInitials, swept, opts100,
            [](const qaik::Pose& T, const qaik::Joint& q0, const qaik::RobotParams& p, const qaik::SolverOptions& o) {
                return qaik::solveQAIK(T, q0, p, o);
            });
        const Summary sAA = runBatch(sweptTargets, sweptInitials, swept, opts100,
            [](const qaik::Pose& T, const qaik::Joint& q0, const qaik::RobotParams& p, const qaik::SolverOptions& o) {
                return qaik::solveQAIK_AA(T, q0, p, o);
            });

        std::cout << std::fixed << std::setprecision(2) << std::setw(9) << ratio
                  << std::setprecision(3) << std::setw(13) << medianRho
                  << std::setprecision(2) << std::setw(15) << unstablePct
                  << std::setw(6) << sQaik.meanTimeUs << " / " << std::setw(6) << sQaik.nonConvPct << "%        "
                  << std::setw(6) << sAA.meanTimeUs << " / " << std::setw(6) << sAA.nonConvPct << "%\n";
    }

    return 0;
}
