#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include <math.h>

#include "IBDmix/lod_calculator.h"

double original_cal_lod(int source_gt, int target_gt, double pb, double aerr,
                        double merr, double minesp) {
  double pa = 1 - pb;
  if (source_gt == 0 && target_gt == 0)
    return log10(((1 - aerr) * (1 - merr) + aerr * merr) / pa /
                 (1 - aerr * (1 - aerr)));
  if (source_gt == 0 && target_gt == 1) {
    double temp = 0.5 * ((1 - aerr) * merr + aerr * (1 - merr)) / pb /
                      (1 - aerr * (1 - aerr)) +
                  0.5 * ((1 - aerr) * (1 - merr) + aerr * merr) / pa /
                      (1 - aerr * (1 - aerr));
    return log10(temp);
  }
  if (source_gt == 0 && target_gt == 2)
    return log10(((1 - aerr) * merr + aerr * (1 - merr) + minesp) / pb /
                 (1 - aerr * (1 - aerr) + minesp));
  if (source_gt == 1 && target_gt == 0)
    return -log10(pa * (1 + 2 * aerr * (1 - aerr)));
  if (source_gt == 1 && target_gt == 1)
    return -log10(2 * pa * pb * (1 + 2 * aerr * (1 - aerr)));
  if (source_gt == 1 && target_gt == 2)
    return -log10(pb * (1 + 2 * aerr * (1 - aerr)));
  if (source_gt == 2 && target_gt == 0)
    return log10(((1 - aerr) * merr + aerr * (1 - merr) + minesp) / pa /
                 (1 - aerr * (1 - aerr) + minesp));
  if (source_gt == 2 && target_gt == 1)
    return log10(0.5 * ((1 - aerr) * (1 - merr) + aerr * merr) / pb /
                     (1 - aerr * (1 - aerr)) +
                 0.5 * ((1 - aerr) * merr + aerr * (1 - merr)) / pa /
                     (1 - aerr * (1 - aerr)));
  if (source_gt == 2 && target_gt == 2)
    return log10(((1 - aerr) * (1 - merr) + aerr * merr) / pb /
                 (1 - aerr * (1 - aerr)));
  return 0;
}

TEST(LodCalculator, LegacyModeMatchesOriginalLod) {
  double pbs[] = {0, 0.01, 0.05, 0.1, 0.5, 0.9, 0.99, 1};
  double aerrs[] = {0.01, 0.02, 0.03};
  double minesps[] = {1e-200, 1e-190, 1e-100};
  char gts[] = {'0', '1', '2', '9'};
  for (double aerr : aerrs)
    for (double minesp : minesps) {
      LodCalculator calc(aerr, 0.002, 2, minesp, true);
      for (double pb : pbs)
        for (char arch : gts) {
          calc.update_lod_cache(arch, pb, true);
          for (char mod : gts) {
            double read = calc.calculate_lod(mod);
            double orig = original_cal_lod(arch - '0', mod - '0', pb, aerr,
                                           calc.get_modern_error(pb), minesp);
            if (isinf(read) && isinf(orig)) continue;
            ASSERT_TRUE(read == orig || abs((read - orig) / orig) < 0.001);
          }
          calc.update_lod_cache(arch, pb, false);  // not selected
          for (char mod : gts) {
            double read = calc.calculate_lod(mod);
            double orig = original_cal_lod(arch - '0', mod - '0', pb, aerr,
                                           calc.get_modern_error(pb), minesp);
            if ((mod == '0' && arch == '2') || (mod == '2' && arch == '0')) {
              if (isinf(read) && isinf(orig)) continue;
              ASSERT_DOUBLE_EQ(read, orig);
            } else {
              ASSERT_EQ(0, read);
            }
          }
        }
    }
}

TEST(LodCalculator, CanGetModernError) {
  LodCalculator calc(0.01, 0.1, 2);

  ASSERT_DOUBLE_EQ(0.1, calc.get_modern_error(0.4));
  ASSERT_DOUBLE_EQ(0.1, calc.get_modern_error(0.6));
  ASSERT_DOUBLE_EQ(0.1, calc.get_modern_error(0.1));
  ASSERT_DOUBLE_EQ(0.1, calc.get_modern_error(0.9));
  ASSERT_DOUBLE_EQ(0.02, calc.get_modern_error(0.01));
  ASSERT_TRUE(abs((calc.get_modern_error(0.99) - 0.02) / 0.02) < 0.001);
}

TEST(LodCalculator, ConditionalRatioHasUnitMeanUnderModernHWE) {
  for (double h : {0.0, 0.01, 0.05}) {
    LodCalculator calc(h);
    for (double p : {0.01, 0.25, 0.5, 0.9, 0.99}) {
      double q = 1 - p;
      for (char archaic : {'0', '1', '2'}) {
        calc.update_lod_cache(archaic, p);
        double mean = q * q * pow(10, calc.calculate_lod('0')) +
                      2 * p * q * pow(10, calc.calculate_lod('1')) +
                      p * p * pow(10, calc.calculate_lod('2'));
        EXPECT_NEAR(1.0, mean, 1e-12) << "archaic=" << archaic << " p=" << p
                                      << " h=" << h;
      }
    }
  }
}

TEST(LodCalculator, ConditionalHeterozygoteSharesEitherAlleleEqually) {
  LodCalculator calc;
  for (double p : {0.1, 0.5, 0.9}) {
    calc.update_lod_cache('1', p);
    // One allele is A or B with equal probability, the other is drawn
    // from the modern population. Divide by the modern HWE genotype mass.
    EXPECT_NEAR(log10(0.5 / (1 - p)), calc.calculate_lod('0'), 1e-12);
    EXPECT_NEAR(log10(0.5 / (2 * p * (1 - p))), calc.calculate_lod('1'),
                1e-12);
    EXPECT_NEAR(log10(0.5 / p), calc.calculate_lod('2'), 1e-12);
  }
}

TEST(LodCalculator, ConditionalHomozygoteNormalizesTheDiscordanceFloor) {
  LodCalculator calc(0, 0, 0, 0.01);
  calc.update_lod_cache('0', 0.5);
  double aa = pow(10, calc.calculate_lod('0'));
  double ab = pow(10, calc.calculate_lod('1'));
  double bb = pow(10, calc.calculate_lod('2'));
  EXPECT_GT(bb, 0);
  EXPECT_NEAR(1.0, 0.25 * aa + 0.5 * ab + 0.25 * bb, 1e-12);
}

TEST(LodCalculator, ConditionalModePreservesFilteredAndMissingScores) {
  LodCalculator conditional, published(0.01, 0.002, 2, 1e-200, true);
  for (char archaic : {'0', '1', '2', '9'}) {
    for (bool selected : {false, true}) {
      conditional.update_lod_cache(archaic, 0.25, selected);
      published.update_lod_cache(archaic, 0.25, selected);
      for (char modern : {'0', '1', '2', '9'}) {
        if (!selected || archaic == '9' || modern == '9')
          EXPECT_DOUBLE_EQ(published.calculate_lod(modern),
                           conditional.calculate_lod(modern));
      }
    }
  }
}
