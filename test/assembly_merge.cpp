#include "AssemblyLayout.h"
#include "Sequence.h"

#include <cassert>

/**
 * Check layout reflection, substitution bases and independent fragment votes.
 *
 * :returns: Zero if read deduplication and opposite-strand merging preserve the layout.
 * :rtype: int
 */
int main() {
    sv2::Contig target;
    target.sequence = "AACGTTGCCATGGTAA";
    sv2::ReadPlacement first;
    first.readKey = "first";
    first.fragment = "shared";
    first.length = 8;
    target.layout.push_back(first);

    sv2::Contig source;
    source.sequence = sv2::reverseComplement(target.sequence);
    sv2::ReadPlacement duplicate = first;
    duplicate.start = 8;
    duplicate.reverse = true;
    source.layout.push_back(duplicate);

    sv2::ReadPlacement mate;
    mate.readKey = "second";
    mate.fragment = "shared";
    mate.start = 4;
    mate.length = 8;
    mate.reverse = true;
    source.layout.push_back(mate);

    sv2::ReadPlacement independent;
    independent.readKey = "third";
    independent.fragment = "independent";
    independent.start = 2;
    independent.length = 8;
    independent.mismatches = 1;
    independent.substitutions.emplace_back(4, 'G');
    source.layout.push_back(independent);

    sv2::mergeAssemblyLayouts(source, target);
    assert(target.layout.size() == 3);
    assert(target.sequence == "AACGTTGCCATGGTAA");
    assert(target.layout[1].start == 4);
    assert(!target.layout[1].reverse);
    assert(target.layout[2].start == 6);
    assert(target.layout[2].reverse);
    assert(target.layout[2].mismatches == 1);
    assert(target.layout[2].substitutions[0].first == 3);
    assert(target.layout[2].substitutions[0].second == 'C');
    assert(target.baseVotes[3][2] == 1);
    assert(target.baseVotes[6][2] == 2);
    assert(target.baseVotes[9][0] == 1);
    assert(target.baseVotes[9][1] == 1);
    assert(target.baseVotes[14][0] == 0);

    // Repeated candidate collapse must not add another copy of the same reads.
    sv2::mergeAssemblyLayouts(source, target);
    assert(target.layout.size() == 3);
    assert(target.baseVotes[6][2] == 2);
    assert(target.baseVotes[9][0] == 1);
    assert(target.baseVotes[9][1] == 1);
    assert(source.layout[2].start == 2);
    return 0;
}
