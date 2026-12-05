/**
 * @file test_profile.cpp
 * @brief Проверки чтения профилей и формул Брэгга.
 */

#include "test_main.hpp"

#include "xrd/profile.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

/// Число пи (своя константа, чтобы не зависеть от M_PI).
constexpr double kPi = 3.14159265358979323846;

/// Каталог во временной папке системы с уникальным именем.
std::filesystem::path tempDir(const std::string& name) {
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                    ("xrd_profile_" + name + "_" + std::to_string(stamp));
  std::filesystem::create_directories(dir);
  return dir;
}

/// Записывает временный файл .mdi с заданным текстом и проверяет, что он создан.
std::string writeTempMdi(const std::string& name, const std::string& text) {
  const std::filesystem::path dir = tempDir(name);
  const std::filesystem::path path = dir / (name + ".mdi");
  std::ofstream out(path, std::ios::binary);
  out << text;
  out.close();
  if (!std::filesystem::exists(path)) return std::string();
  return path.string();
}

/// Удаляет временный файл вместе с каталогом.
void removeTemp(const std::string& path) {
  if (path.empty()) return;
  const std::filesystem::path file(path);
  std::error_code code;
  std::filesystem::remove_all(file.parent_path(), code);
}

}  // namespace

TEST(profile_reads_canonical_mdi) {
  std::string text =
      "File format: STOE .mdi\n"
      "Version: 1.0\n"
      "Sample: SrW N5\n"
      "Two theta range: 5.000 10.000 deg\n"
      "Two theta step: 0.500 deg\n"
      "Number of points: 11\n"
      "Anode: cu 1.54184\n"
      "Monochromator: ON\n";
  for (int i = 0; i < 11; ++i) {
    text += std::to_string(100 + i) + ".0\n";
  }
  text += "-1 0 0\n";

  const std::string path = writeTempMdi("xrd_test_profile.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);

  REQUIRE(read.error.empty());
  REQUIRE(read.profile.size() == static_cast<std::size_t>(11));
  REQUIRE(!read.profile.two_theta_deg.empty());
  REQUIRE(!read.profile.intensity.empty());
  REQUIRE(!read.profile.spectrum.empty());
  REQUIRE(read.profile.monochromator.has_value());
  REQUIRE(read.profile.declared_n_points.has_value());
  CHECK_NEAR(read.profile.two_theta_deg.front(), 5.0, 1e-12);
  CHECK_NEAR(read.profile.two_theta_deg.back(), 10.0, 1e-12);
  CHECK_NEAR(read.profile.step_mean(), 0.5, 1e-12);
  CHECK(read.profile.has_tail);
  CHECK_STR_EQ(read.profile.tail_raw, "-1 0 0");
  CHECK(read.profile.has_sigma == false);
  CHECK(read.profile.spectrum.size() == 1);
  CHECK_NEAR(read.profile.spectrum.front().wavelength_A, 1.54184, 1e-12);
  CHECK_STR_EQ(read.profile.spectrum.front().source, "header");
  CHECK(read.profile.monochromator.has_value());
  CHECK(*read.profile.monochromator);
  CHECK_STR_EQ(read.profile.anode, "cu");
  CHECK_EQ(read.profile.declared_n_points.value_or(0), static_cast<std::size_t>(11));
}

TEST(profile_rejects_point_count_mismatch) {
  std::string text =
      "Two theta range: 5.000 10.000 deg\n"
      "Two theta step: 0.500 deg\n"
      "Number of points: 11\n"
      "10.0\n"
      "11.0\n"
      "-1 0 0\n";
  const std::string path = writeTempMdi("xrd_test_profile_bad.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
}

TEST(profile_rejects_missing_axis) {
  std::string text =
      "Number of points: 2\n"
      "10.0\n"
      "11.0\n";
  const std::string path = writeTempMdi("xrd_test_profile_noaxis.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
}

TEST(profile_text_two_columns) {
  const std::filesystem::path dir = tempDir("text");
  const std::filesystem::path file = dir / "xrd_test_profile.txt";
  {
    std::ofstream out(file, std::ios::binary);
    out << "# two_theta_deg intensity" << std::endl;
    out << "10.0 100" << std::endl;
    out << "20.0 200" << std::endl;
    out << "30.0 150" << std::endl;
  }
  REQUIRE(std::filesystem::exists(file));
  const xrd::ProfileRead read = xrd::readTextProfile(file.string());
  removeTemp(file.string());
  REQUIRE(read.error.empty());
  REQUIRE(read.profile.size() == static_cast<std::size_t>(3));
  REQUIRE(read.profile.intensity.size() > 1);
  CHECK_NEAR(read.profile.intensity[1], 200.0, 1e-12);
}

TEST(bragg_law_round_trip) {
  const double d = 3.25621;
  const double lambda = 1.54184;
  double two_theta = 0.0;
  CHECK(xrd::twoThetaFromD(d, lambda, two_theta));
  // 2θ = 2·arcsin(λ / 2d)
  const double expected =
      2.0 * std::asin(lambda / (2.0 * d)) * 180.0 / kPi;
  CHECK_NEAR(two_theta, expected, 1e-9);
  CHECK_NEAR(xrd::braggD(two_theta, lambda), d, 1e-9);
}

TEST(crop_profile_limits_range) {
  xrd::Profile profile;
  for (int i = 0; i < 100; ++i) {
    profile.two_theta_deg.push_back(5.0 + 0.1 * i);
    profile.intensity.push_back(100.0 + i);
  }
  const xrd::Profile cropped = xrd::cropProfile(profile, 10.0, 15.0);
  CHECK(cropped.size() > 0);
  CHECK(cropped.two_theta_min() >= 10.0 - 1e-9);
  CHECK(cropped.two_theta_max() <= 15.0 + 1e-9);
}
