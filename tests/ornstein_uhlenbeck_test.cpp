#include "stochastic_models/hitting_times/hitting_time_ornstein_uhlenbeck.h"
#include "stochastic_models/likelihood/ornstein_uhlenbeck_likelihood.h"
#include "stochastic_models/sde/ornstein_uhlenbeck.h"
#include "support/expected_values.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <vector>
/**
 * @test Tests the output of the
 * OrnsteinUhlenbeckModel::getUnconditionalVariance method and asserts that it
 * is near the expected value.
 *
 */
TEST(OrnsteinUhlenbeckModelTest, getUnconditionalVarianceOutputTest) {
  const double tolerance = 1e-9;
  // Instantiate model and generate output of hitting time core function.
  OrnsteinUhlenbeckModel model(0.5, 0.02, 0.05);
  const double output = model.getUnconditionalVariance();

  // Assert that the value is near the expected value.
  EXPECT_NEAR(
      output,
      expected::ornstein_uhlenbeck_model_test::
          get_unconditional_variance_output_test,
      tolerance
  ) << "OrnsteinUhlenbeckModel not calculating "
       "correct value for getUnconditionalVariance method.";
}
/**
 * @test Tests that OrnsteinUhlenbeckModel::getMean returns the mu value passed
 * to the constructor.
 *
 */
TEST(OrnsteinUhlenbeckModelTest, getMeanOutputTest) {
  const double mu = 0.5;
  OrnsteinUhlenbeckModel model(mu, 0.02, 0.05);

  EXPECT_EQ(model.getMean(), mu)
      << "OrnsteinUhlenbeckModel::getMean did not return the mu value passed "
         "to the constructor.";
}
/**
 * @test Conditional variance over a step t must equal
 * sigma^2 * (1 - exp(-2 alpha t)) / (2 alpha).
 */
TEST(OrnsteinUhlenbeckModelTest, getConditionalVarianceOutputTest) {
  OrnsteinUhlenbeckModel model(0.5, 0.02, 0.05);
  EXPECT_NEAR(
      model.getConditionalVariance(1.0),
      expected::ornstein_uhlenbeck_model_test::
          get_conditional_variance_output_test_step_1,
      1e-9
  ) << "OrnsteinUhlenbeckModel conditional variance wrong at t = 1.";
  EXPECT_NEAR(
      model.getConditionalVariance(2.0),
      expected::ornstein_uhlenbeck_model_test::
          get_conditional_variance_output_test_step_2,
      1e-9
  ) << "OrnsteinUhlenbeckModel conditional variance wrong at t = 2.";
}
/**
 * @test Conditional variance at alpha = 0 must take the sigma^2 * t limit, and
 * the closed form must stay continuous with that limit for an alpha near 0.
 */
TEST(OrnsteinUhlenbeckModelTest, getConditionalVarianceZeroAlphaLimitTest) {
  OrnsteinUhlenbeckModel zero_alpha(0.5, 0.0, 0.05);
  EXPECT_NEAR(
      zero_alpha.getConditionalVariance(1.0),
      expected::ornstein_uhlenbeck_model_test::
          get_conditional_variance_zero_alpha_limit_test_zero_alpha_step_1,
      1e-12
  ) << "OrnsteinUhlenbeckModel conditional variance wrong at alpha = 0, "
       "t = 1.";
  EXPECT_NEAR(
      zero_alpha.getConditionalVariance(2.0),
      expected::ornstein_uhlenbeck_model_test::
          get_conditional_variance_zero_alpha_limit_test_zero_alpha_step_2,
      1e-12
  ) << "OrnsteinUhlenbeckModel conditional variance wrong at alpha = 0, "
       "t = 2.";

  OrnsteinUhlenbeckModel near_zero_alpha(0.5, 1.1e-12, 0.05);
  EXPECT_NEAR(
      near_zero_alpha.getConditionalVariance(1.0),
      expected::ornstein_uhlenbeck_model_test::
          get_conditional_variance_zero_alpha_limit_test_near_zero_alpha_step_1,
      1e-12
  ) << "OrnsteinUhlenbeckModel conditional variance discontinuous near "
       "alpha = 0.";
}
/**
 * @test Conditional variance for a nonzero alpha below 1e-12 must follow the
 * closed form. Over a step of 1000 the limit sigma^2 * t is 5e-10 relative
 * above it.
 */
TEST(OrnsteinUhlenbeckModelTest, getConditionalVarianceSmallAlphaLongStepTest) {
  const OrnsteinUhlenbeckModel small_alpha(0.5, 5e-13, 0.05);
  EXPECT_NEAR(
      small_alpha.getConditionalVariance(1000.0),
      expected::ornstein_uhlenbeck_model_test::
          get_conditional_variance_small_alpha_long_step_test,
      1e-12
  ) << "OrnsteinUhlenbeckModel conditional variance takes the alpha = 0 "
       "limit for a nonzero alpha.";
}
/**
 * @test Conditional variance for a subnormal alpha of either sign must equal
 * the limit sigma^2 * t, because the closed form loses precision in a
 * subnormal exponent. At a step of 0.3 the closed form returns sigma^2 * 0.5.
 */
TEST(OrnsteinUhlenbeckModelTest, getConditionalVarianceSubnormalAlphaTest) {
  for (const double alpha :
       {std::numeric_limits<double>::denorm_min(),
        -std::numeric_limits<double>::denorm_min()}) {
    const OrnsteinUhlenbeckModel subnormal_alpha(0.5, alpha, 0.05);
    EXPECT_NEAR(
        subnormal_alpha.getConditionalVariance(0.3),
        expected::ornstein_uhlenbeck_model_test::
            get_conditional_variance_subnormal_alpha_test,
        1e-15
    ) << "OrnsteinUhlenbeckModel conditional variance leaves the limit for "
         "alpha = "
      << alpha << ".";
  }
}
/**
 * @test Conditional variance for a growing process must stay finite while the
 * closed form is finite. With alpha = -0.05 and t = 7095 the quotient
 * -expm1(-2 alpha t) / (2 alpha) overflows, and the variance is about
 * 1.35e307.
 */
TEST(OrnsteinUhlenbeckModelTest, getConditionalVarianceNearOverflowTest) {
  const OrnsteinUhlenbeckModel growing_alpha(0.5, -0.05, 0.1);
  const double expected_variance = expected::ornstein_uhlenbeck_model_test::
      get_conditional_variance_near_overflow_test;
  EXPECT_NEAR(
      growing_alpha.getConditionalVariance(7095.0), expected_variance,
      1e-12 * expected_variance
  ) << "OrnsteinUhlenbeckModel conditional variance overflows before the "
       "closed form does.";
}
/**
 * @test Conditional variance must keep its precision when sigma^2 times the
 * decay term is subnormal. With alpha = 1e-300 and sigma = 1e-10 that product
 * is about 2e-320, and the variance over a step of 1 is sigma^2.
 */
TEST(OrnsteinUhlenbeckModelTest, getConditionalVarianceSubnormalProductTest) {
  const OrnsteinUhlenbeckModel small_sigma(0.5, 1e-300, 1e-10);
  const double expected_variance = expected::ornstein_uhlenbeck_model_test::
      get_conditional_variance_subnormal_product_test;
  EXPECT_NEAR(
      small_sigma.getConditionalVariance(1.0), expected_variance,
      1e-12 * expected_variance
  ) << "OrnsteinUhlenbeckModel conditional variance loses precision when "
       "sigma^2 * -expm1(-2 alpha t) is subnormal.";
}
/**
 * @test Tests the output of the
 * HittingTimeOrnsteinUhlenbeck::hittingTimeDensityCore method and asserts that
 * it is near the expected value.
 *
 */
TEST(HittingTimeOrnsteinUhlenbeckTest, hittingTimeCoreOutputTest) {
  const double tolerance = 1e-9;
  // Instantiate model and generate output of hitting time core function.
  HittingTimeOrnsteinUhlenbeck hitting_time_kernel(0.5, 0.02, 0.05);
  const double output = hitting_time_kernel.hittingTimeDensityCore(0.3);

  // Assert that the value is near the expected value.
  EXPECT_NEAR(
      output,
      expected::hitting_time_ornstein_uhlenbeck_test::
          hitting_time_core_output_test,
      tolerance
  ) << "OrnsteinUhlenbeckModel not calculating "
       "correct value for hitting time density.";
}
/**
 * @test Tests the output of the
 * HittingTimeOrnsteinUhlenbeck::optimalTradingFCore method and asserts that it
 * is near the expected value.
 *
 */
TEST(HittingTimeOrnsteinUhlenbeckTest, optimalTradingFCoreOutputTest) {
  const double tolerance = 1e-9;
  // Instantiate model and generate output of first passage time core
  // function F.
  HittingTimeOrnsteinUhlenbeck hitting_time_kernel(0.5, 0.02, 0.05);
  const double output = hitting_time_kernel.optimalTradingFCore(0.3, 0.1, 0.02);
  // Expect equality for output.
  EXPECT_NEAR(
      output,
      expected::hitting_time_ornstein_uhlenbeck_test::
          optimal_trading_f_core_output_test,
      tolerance
  ) << "HittingTimeOrnsteinUhlenbeck not calculating "
       "correct value for first passage time F function.";
}
/**
 * @test Tests the output of the
 * HittingTimeOrnsteinUhlenbeck::optimalTradingGCore method and asserts that it
 * is near the expected value.
 *
 */
TEST(HittingTimeOrnsteinUhlenbeckTest, optimalTradingGCoreOutputTest) {
  const double tolerance = 1e-9;
  // Instantiate model and generate output of first passage time core
  // function G.
  HittingTimeOrnsteinUhlenbeck hitting_time_kernel(0.5, 0.02, 0.05);
  const double output = hitting_time_kernel.optimalTradingGCore(0.3, 0.1, 0.02);
  // Expect equality for output.
  EXPECT_NEAR(
      output,
      expected::hitting_time_ornstein_uhlenbeck_test::
          optimal_trading_g_core_output_test,
      tolerance
  ) << "HittingTimeOrnsteinUhlenbeck not calculating "
       "correct value for first passage time G function.";
}
/**
 * @test Tests the output of the
 * HittingTimeOrnsteinUhlenbeck::optimalTradingLCore method and asserts that it
 * is near the expected value.
 *
 */
TEST(HittingTimeOrnsteinUhlenbeckTest, optimalTradingLCoreOutputTest) {
  const double tolerance = 1e-9;
  // Instantiate model and generate output of core function L.
  HittingTimeOrnsteinUhlenbeck hitting_time_kernel(0.3, 8, 0.3);
  const double output = hitting_time_kernel.optimalTradingLCore(0.05, 0.02);
  // Expect equality for output.
  EXPECT_NEAR(
      output,
      expected::hitting_time_ornstein_uhlenbeck_test::
          optimal_trading_l_core_output_test,
      tolerance
  ) << "HittingTimeOrnsteinUhlenbeck not calculating correct value for L "
       "function.";
}
/**
 * @test A path simulated with sigma > 0 must carry continuous Gaussian noise of
 * a plausible magnitude. A simulator must keep per-step variance near sigma^2
 * scale, so we assert the variance sits in a plausible band [1e-6, 100): the
 * lower bound rejects a dead/zero-noise path, the upper bound rejects a
 * truncation/UB explosion. Independent of the (internally random) seed.
 */
TEST(OrnsteinUhlenbeckModelTest, SimulateCarriesStochasticNoise) {
  const double start = 0.5;
  const unsigned int size = 500;
  const unsigned int t = 1;

  // sigma == 0: the exact-scheme diffusion sd is zero regardless of draws, so
  // this path is fully deterministic and identical run-to-run.
  OrnsteinUhlenbeckModel drift_only(0.5, 0.1, 0.0);
  const std::vector<double> baseline = drift_only.Simulate(start, size, t);

  // sigma > 0: a correct simulator injects continuous Gaussian noise, so the
  // path's increments must vary (positive sample variance) and the path must
  // differ from the deterministic baseline.
  OrnsteinUhlenbeckModel with_noise(0.5, 0.1, 0.3);
  const std::vector<double> noisy = with_noise.Simulate(start, size, t);

  ASSERT_EQ(baseline.size(), noisy.size());

  // Sample variance of the step-to-step increments of the noisy path.
  double mean_inc = 0.0;
  for (std::size_t i = 1; i < noisy.size(); ++i)
    mean_inc += noisy[i] - noisy[i - 1];
  mean_inc /= static_cast<double>(noisy.size() - 1);
  double var_inc = 0.0;
  for (std::size_t i = 1; i < noisy.size(); ++i) {
    const double d = (noisy[i] - noisy[i - 1]) - mean_inc;
    var_inc += d * d;
  }
  var_inc /= static_cast<double>(noisy.size() - 1);

  EXPECT_GT(
      var_inc, 1e-6
  ) << "OU Simulate increments show no stochastic variation.";
  EXPECT_LT(var_inc, 100.0)
      << "OU increments are implausibly large — integer-truncation/UB bug "
         "inflates the noise term (legitimate per-step variance ~0.1).";
  EXPECT_NE(noisy, baseline)
      << "OU noisy path is identical to the deterministic drift-only path.";
}
/**
 * @test size = 0 previously wrapped to 4294967295 in `sample(size - 1)`,
 * attempting a ~34 GB allocation. It must be rejected up front.
 */
TEST(OrnsteinUhlenbeckValidationTest, simulateRejectsZeroSize) {
  const OrnsteinUhlenbeckModel model(0.5, 0.01, 0.0067);
  EXPECT_THROW(model.Simulate(0.0, 0, 1), std::invalid_argument)
      << "Simulate accepted size == 0.";
}
/**
 * @test A step that is 0, negative or not finite must be rejected. The exact
 * scheme is defined for a positive finite step only.
 */
TEST(OrnsteinUhlenbeckValidationTest, simulateRejectsInvalidStep) {
  const OrnsteinUhlenbeckModel model(0.5, 0.01, 0.0067);
  for (const double step :
       {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity()}) {
    EXPECT_THROW(model.Simulate(0.0, 10, step), std::invalid_argument)
        << "Simulate accepted t = " << step << ".";
  }
}
/**
 * @test The drift over a step of 0.5 must equal the closed-form mean
 * mu + (x - mu) * exp(-alpha t). With a noise of 0 the step returns that mean
 * alone.
 */
TEST(OrnsteinUhlenbeckModelTest, CoreEquationFractionalStepMeanTest) {
  const OrnsteinUhlenbeckModel model(0.5, 0.3, 0.1);
  const double expected_mean = expected::ornstein_uhlenbeck_model_test::
      core_equation_fractional_step_mean_test;
  EXPECT_NEAR(
      model.coreEquation(2.0, 0.0, 0.5), expected_mean, 1e-12 * expected_mean
  ) << "OrnsteinUhlenbeckModel drift is off for a step of 0.5.";
}
/**
 * @test Per-step sample variance of simulated residuals must match the
 * closed-form conditional variance for the steps 0.5, 1 and 3. Tolerance 10%
 * (~10 standard errors of a variance estimate at n = 20000).
 */
TEST(OrnsteinUhlenbeckModelTest, SimulatorVarianceMatchesConditionalVariance) {
  const double mu = 1.0, alpha = 0.5, sigma = 0.3;
  OrnsteinUhlenbeckModel model(mu, alpha, sigma);
  for (const double step : {0.5, 1.0, 3.0}) {
    const std::vector<double> path = model.Simulate(mu, 20000, step);
    const double decay = std::exp(-alpha * step);
    double sum_sq = 0.0;
    for (std::size_t i = 1; i < path.size(); ++i) {
      const double residual =
          path[i] - (path[i - 1] * decay + mu * (1 - decay));
      sum_sq += residual * residual;
    }
    const double sample_variance =
        sum_sq / static_cast<double>(path.size() - 1);
    const double expected = model.getConditionalVariance(step);
    EXPECT_NEAR(sample_variance, expected, 0.1 * expected)
        << "OU simulator per-step variance off at t = " << step << ".";
  }
}
/**
 * @test Simulate with known parameters, estimate with the MLE, recover the
 * inputs. For t = 2 the unit-step estimator sees an exact OU with
 * alpha' = 2 alpha and sigma' = sigma * sqrt(2) (mu unchanged) — see
 * docs/derivations/sde-mle-derivations.md. Tolerances >= 6 standard errors
 * at n = 50000; the seed fixes the path so that a failure reproduces.
 */
TEST(OrnsteinUhlenbeckModelTest, SimulateEstimateRoundTrip) {
  const double mu = 1.0, alpha = 0.7, sigma = 0.5;
  const OrnsteinUhlenbeckModel model(mu, alpha, sigma, std::uint64_t{40});
  OrnsteinUhlenbeckLikelihood likelihood;

  const std::vector<double> path1 = model.Simulate(mu, 50000, 1);
  const OrnsteinUhlenbeckParameters p1 =
      likelihood.calculateParameters(likelihood.calculateComponents(path1));
  EXPECT_NEAR(p1.mu, mu, 0.05) << "OU round trip fails to recover mu at t=1.";
  EXPECT_NEAR(p1.alpha, alpha, 0.08)
      << "OU round trip fails to recover alpha at t=1.";
  EXPECT_NEAR(p1.sigma, sigma, 0.03)
      << "OU round trip fails to recover sigma at t=1.";

  const std::vector<double> path2 = model.Simulate(mu, 50000, 2);
  const OrnsteinUhlenbeckParameters p2 =
      likelihood.calculateParameters(likelihood.calculateComponents(path2));
  EXPECT_NEAR(p2.mu, mu, 0.05) << "OU round trip fails to recover mu at t=2.";
  EXPECT_NEAR(p2.alpha, 2 * alpha, 0.12)
      << "OU round trip fails to recover alpha * t at t=2.";
  EXPECT_NEAR(p2.sigma, sigma * std::sqrt(2.0), 0.03)
      << "OU round trip fails to recover sigma * sqrt(t) at t=2.";
}

/**
 * @test 2 models built with the same seed simulate the same path and a third
 * seed changes it. Exact equality is the reproducibility claim, as in
 * GaussianSeedingTest, not a numerical result.
 */
TEST(OrnsteinUhlenbeckModelTest, SeededSimulateIsReproducible) {
  const OrnsteinUhlenbeckModel first(1.0, 0.7, 0.5, std::uint64_t{7});
  const OrnsteinUhlenbeckModel second(1.0, 0.7, 0.5, std::uint64_t{7});
  const OrnsteinUhlenbeckModel other(1.0, 0.7, 0.5, std::uint64_t{8});
  const std::vector<double> path = first.Simulate(1.0, 50, 1);
  EXPECT_EQ(path, second.Simulate(1.0, 50, 1))
      << "OU models with the same seed simulate different paths.";
  EXPECT_NE(path, other.Simulate(1.0, 50, 1))
      << "OU models with different seeds simulate the same path.";
}
