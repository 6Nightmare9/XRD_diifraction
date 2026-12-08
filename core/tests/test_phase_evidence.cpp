/**
 * @file test_phase_evidence.cpp
 * @brief Фазовые свидетельства: один наблюдаемый максимум — одно свидетельство.
 *
 * Проверяется главное правило контракта (docs/CONTRACT_GROUPS_RU.md):
 *
 *   1. ОДИН ИЗМЕРЕННЫЙ МАКСИМУМ — ОДНО НЕЗАВИСИМОЕ СВИДЕТЕЛЬСТВО.
 *      Несколько отражений, попавших в один максимум, дают одну группу и
 *      один голос: математическое разложение максимума не создаёт
 *      дополнительных голосов в пользу фазы.
 *   2. СПЕКТРАЛЬНЫЕ КОМПОНЕНТЫ ОДНОГО ОТРАЖЕНИЯ (Kα1/Kα2) — одна группа и
 *      одно свидетельство, даже если они наблюдаются как два максимума.
 *   3. ОБРАТНЫЙ СЛУЧАЙ: одна и та же фаза, описанная РАЗНЫМИ измеренными
 *      максимумами, даёт несколько свидетельств.
 *   4. РАЗДЕЛЕНИЕ ГОЛОСА: если один максимум объясняют несколько кандидатов,
 *      голос делится между ними (сумма голосов на группу = 1).
 *   5. ПРОИСХОЖДЕНИЕ ГРУППЫ видно в отчёте: "measured", "spectral",
 *      "overlap", "mixed" — с объяснением, почему группа дала один голос.
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"
#include "xrd/ranking.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace {

/// Отражение (h, k, l).
xrd::Hkl hkl(int h, int k, int l) {
    xrd::Hkl value;
    value.h = h;
    value.k = k;
    value.l = l;
    return value;
}

/// Сопоставление отражения с наблюдаемым максимумом.
xrd::MatchedRef match(int h, int k, int l, int peak_index, double two_theta,
                       const std::string& reflection_id) {
    xrd::MatchedRef value;
    value.hkl = hkl(h, k, l);
    value.two_theta_deg = two_theta;
    value.observed_two_theta_deg = two_theta;
    value.observed_peak_index = peak_index;
    value.reflection_id = reflection_id;
    value.phase_id = "SYN-CUB";
    return value;
}

}  // namespace

// --- 1. Один максимум с двумя отражениями — одно свидетельство -------------

TEST(phase_evidence_one_peak_two_reflections_is_one_vote) {
    std::vector<xrd::MatchedRef> matched = {
        match(3, 0, 0, 0, 55.0, "SYN-CUB#3,0,0"),
        match(3, 1, 1, 0, 55.2, "SYN-CUB#3,1,1"),
    };

    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(matched);
    CHECK_EQ(counters.n_observed_groups, 1);
    CHECK_EQ(counters.n_new_evidence, 1);
    CHECK_EQ(counters.n_matched_hkl, 2);
    CHECK_EQ(counters.n_spectral_duplicates, 1);
    REQUIRE(counters.groups.size() == 1);
    CHECK_STR_EQ(counters.groups[0].origin, "overlap");
    CHECK_EQ(counters.groups[0].n_reflections, 2);
    CHECK_EQ(counters.groups[0].n_removed_votes, 1);
    CHECK(counters.groups[0].is_new);
}

// --- 2. Дублет Kα1/Kα2 одного отражения — одно свидетельство --------------

TEST(phase_evidence_doublet_two_peaks_is_one_vote) {
    std::vector<xrd::MatchedRef> matched = {
        match(3, 0, 0, 0, 55.0, "SYN-CUB#3,0,0"),
        match(3, 0, 0, 1, 55.4, "SYN-CUB#3,0,0"),
    };

    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(matched);
    CHECK_EQ(counters.n_observed_groups, 1);
    CHECK_EQ(counters.n_new_evidence, 1);
    CHECK_EQ(counters.n_matched_hkl, 1);
    CHECK_EQ(counters.n_spectral_duplicates, 1);
    REQUIRE(counters.groups.size() == 1);
    CHECK_STR_EQ(counters.groups[0].origin, "spectral");
    CHECK_EQ(counters.groups[0].n_components, 2);
    // Группа объединяет оба наблюдаемых максимума одного отражения.
    REQUIRE(counters.groups[0].observed_peak_indices.size() == 2);
}

// --- 3. Обратный случай: разные максимумы — разные свидетельства ----------

TEST(phase_evidence_two_peaks_are_two_votes) {
    std::vector<xrd::MatchedRef> matched = {
        match(3, 0, 0, 0, 55.0, "SYN-CUB#3,0,0"),
        match(4, 0, 0, 1, 63.0, "SYN-CUB#4,0,0"),
    };

    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(matched);
    CHECK_EQ(counters.n_observed_groups, 2);
    CHECK_EQ(counters.n_new_evidence, 2);
    CHECK_EQ(counters.n_matched_hkl, 2);
    CHECK_EQ(counters.n_spectral_duplicates, 0);
    REQUIRE(counters.groups.size() == 2);
    CHECK_STR_EQ(counters.groups[0].origin, "measured");
    CHECK(counters.groups[0].is_new);
    CHECK(counters.groups[1].is_new);
}

// --- 4. Пик, объяснённый активной фазой, свидетельством не является ------

TEST(phase_evidence_peak_explained_by_active_is_not_new) {
    xrd::MatchedRef line = match(3, 0, 0, 0, 55.0, "SYN-CUB#3,0,0");
    line.overlap = true;
    std::vector<xrd::MatchedRef> matched = {line};

    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(matched);
    CHECK_EQ(counters.n_observed_groups, 1);
    CHECK_EQ(counters.n_new_evidence, 0);
    REQUIRE(counters.groups.size() == 1);
    CHECK(!counters.groups[0].is_new);
    CHECK_STR_EQ(counters.groups[0].status, "explained_by_active");
}

// --- 5. Разделение голоса между претендентами -----------------------------

TEST(phase_evidence_shared_peak_splits_the_vote) {
    std::vector<xrd::MatchedRef> first = {match(3, 0, 0, 0, 55.0, "SYN-A#3,0,0")};
    std::vector<xrd::MatchedRef> second = {match(3, 0, 1, 0, 55.1, "SYN-B#3,0,1")};
    const std::vector<std::vector<xrd::MatchedRef>> all = {first, second};

    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(first, &all);
    CHECK_EQ(counters.n_observed_groups, 1);
    CHECK_EQ(counters.n_new_evidence, 1);
    CHECK_EQ(counters.n_shared_groups, 1);
    REQUIRE(counters.groups.size() == 1);
    CHECK(counters.groups[0].is_shared);
    CHECK_EQ(counters.groups[0].n_claimants, 2);
    // Голос делится: сумма голосов двух кандидатов на одну группу = 1.
    CHECK(counters.groups[0].vote > 0.49);
    CHECK(counters.groups[0].vote < 0.51);
    const xrd::EvidenceCounters other = xrd::ranking::evidenceCounters(second, &all);
    CHECK(std::fabs(counters.evidence_score + other.evidence_score - 1.0) < 1e-9);
}

// --- 6. Причина решения сохраняется в группе ------------------------------

TEST(phase_evidence_group_keeps_reason) {
    std::vector<xrd::MatchedRef> matched = {
        match(3, 0, 0, 0, 55.0, "SYN-CUB#3,0,0"),
        match(3, 1, 1, 0, 55.2, "SYN-CUB#3,1,1"),
    };

    const xrd::EvidenceCounters counters = xrd::ranking::evidenceCounters(matched);
    REQUIRE(counters.groups.size() == 1);
    CHECK(!counters.groups[0].origin_reason.empty());
    CHECK(!counters.groups[0].status.empty());
}
