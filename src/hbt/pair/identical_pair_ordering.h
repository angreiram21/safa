/**
 * @file identical_pair_ordering.h
 * @brief Choice of pair orientations for identical HBT particles.
 */
#ifndef SMASH_AFTERBURNER_ANALYSIS_HBT_PAIR_IDENTICAL_PAIR_ORDERING_H
#define SMASH_AFTERBURNER_ANALYSIS_HBT_PAIR_IDENTICAL_PAIR_ORDERING_H

namespace hbt {

/**
 * @brief Identical-particle pair iteration mode; self-pairs are always excluded.
 */
enum class IdenticalPairOrdering {
    Unique,   ///< Visit each unordered pair once (i < j).
    Ordered   ///< Visit both orientations (i != j).
};

}  // namespace hbt

#endif  // SMASH_AFTERBURNER_ANALYSIS_HBT_PAIR_IDENTICAL_PAIR_ORDERING_H
