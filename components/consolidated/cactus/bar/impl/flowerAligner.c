/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include "endAligner.h"
#include "flowerAligner.h" // so the compiler holds the definitions here to the declarations
#include "cactus.h"
#include "sonLib.h"
#include "adjacencySequences.h"
#include "pairwiseAligner.h"
#include <stdint.h>
#include <string.h>

stList *getInducedAlignment(stSortedSet *endAlignment, AdjacencySequence *adjacencySequence) {
    /*
     * Gets an ordered list of pairs from the end alignment for the given adjacency sequence.
     */
    stList *inducedAlignment = stList_construct();
    if (adjacencySequence->strand) {
        AlignedPair *alignedPair = alignedPair_construct(adjacencySequence->subsequenceIdentifier,
                adjacencySequence->start - 1, adjacencySequence->strand, 0, 0, 0, 0, 0);
        AlignedPair *alignedPair2 = stSortedSet_searchGreaterThan(endAlignment, alignedPair);
        if (alignedPair2 != NULL) {
            stSortedSetIterator *it = stSortedSet_getIteratorFrom(endAlignment, alignedPair2);
            while ((alignedPair2 = stSortedSet_getNext(it)) != NULL) {
                if (alignedPair2->subsequenceIdentifier == adjacencySequence->subsequenceIdentifier) {
                    if (alignedPair2->position >= adjacencySequence->start + adjacencySequence->length) {
                        break;
                    }
                    assert(alignedPair2->position >= adjacencySequence->start);
                    if (alignedPair2->strand == adjacencySequence->strand) {
                        stList_append(inducedAlignment, alignedPair2);
                    }
                } else {
                    break;
                }
            }
            stSortedSet_destructIterator(it);
        }
        alignedPair_destruct(alignedPair->reverse);
        alignedPair_destruct(alignedPair);
    } else {
        AlignedPair *alignedPair = alignedPair_construct(adjacencySequence->subsequenceIdentifier,
                adjacencySequence->start + 1, adjacencySequence->strand, 0, 0, 0, 0, 0);
        AlignedPair *alignedPair2 = stSortedSet_searchLessThan(endAlignment, alignedPair);
        if (alignedPair2 != NULL) {
            stSortedSetIterator *it = stSortedSet_getIteratorFrom(endAlignment, alignedPair2);
            stSortedSet_getNext(it);
            stSortedSet_getNext(it); //shift it up..
            while ((alignedPair2 = stSortedSet_getPrevious(it)) != NULL) {
                if (alignedPair2->subsequenceIdentifier == adjacencySequence->subsequenceIdentifier) {
                    if (alignedPair2->position <= adjacencySequence->start - adjacencySequence->length) {
                        break;
                    }
                    assert(alignedPair2->position <= adjacencySequence->start);
                    if (alignedPair2->strand == adjacencySequence->strand) {
                        stList_append(inducedAlignment, alignedPair2);
                    }
                } else {
                    break;
                }
            }
            stSortedSet_destructIterator(it);
        }
        alignedPair_destruct(alignedPair->reverse);
        alignedPair_destruct(alignedPair);
    }
    /*
     * Check the induced alignment
     */
    for (int64_t i = 0; i < stList_length(inducedAlignment); i++) {
        AlignedPair *alignedPair = stList_get(inducedAlignment, i);
        (void) alignedPair;
        assert(alignedPair->subsequenceIdentifier == adjacencySequence->subsequenceIdentifier);
        assert(alignedPair->strand == adjacencySequence->strand);
        if (adjacencySequence->strand) {
            assert(alignedPair->position >= adjacencySequence->start);
            assert(alignedPair->position < adjacencySequence->start + adjacencySequence->length);
        } else {
            assert(alignedPair->position <= adjacencySequence->start);
            assert(alignedPair->position > adjacencySequence->start - adjacencySequence->length);
        }
    }
    return inducedAlignment;
}

/*
 * Runs along and cumulate the score of the pairs, traversing forward through the induced alignment.
 */
static int64_t *cumulateScoreForward(stList *inducedAlignment1) {
    int64_t *iA = st_malloc(sizeof(int64_t) * stList_length(inducedAlignment1));
    int64_t totalScore = 0;
    for (int64_t i = 0; i < stList_length(inducedAlignment1); i++) {
        AlignedPair *alignedPair = stList_get(inducedAlignment1, i);
        totalScore += alignedPair->score;
        iA[i] = totalScore;
    }
    return iA;
}

/*
 * Runs along and cumulate the score of the pairs, traversing backward through the induced alignment.
 */
static int64_t *cumulateScoreBackward(stList *inducedAlignment1) {
    int64_t *iA = st_malloc(sizeof(int64_t) * stList_length(inducedAlignment1));
    int64_t totalScore = 0;
    for (int64_t i = stList_length(inducedAlignment1) - 1; i >= 0; i--) {
        AlignedPair *alignedPair = stList_get(inducedAlignment1, i);
        totalScore += alignedPair->score;
        iA[i] = totalScore;
    }
    return iA;
}

/*
 * Chooses a point along the adjacency sequence at which to filter the two alignments,
 */
static int64_t getCutOff(stList *inducedAlignment1, stList *inducedAlignment2, int64_t *cutOff1, int64_t *cutOff2) {
    int64_t *cScore1 = cumulateScoreForward(inducedAlignment1);
    int64_t *cScore2 = cumulateScoreBackward(inducedAlignment2);

    //Check the score arrays for sanity..
    for (int64_t i = 1; i < stList_length(inducedAlignment1); i++) {
        assert(cScore1[i - 1] < cScore1[i]);
    }
    for (int64_t i = 1; i < stList_length(inducedAlignment2); i++) {
        assert(cScore2[i - 1] > cScore2[i]);
    }

    //Find the score threshold by iterating along each alignment.
    *cutOff1 = 0;
    *cutOff2 = 0;
    int64_t maxScore = -1;
    if (stList_length(inducedAlignment2) > 0) {
        maxScore = cScore2[0];
    }
    int64_t j = 0;
    int64_t pPos1 = INT64_MIN, pPos2 = INT64_MIN;
    for (int64_t i = 0; i < stList_length(inducedAlignment1); i++) {
        AlignedPair *alignedPair1 = stList_get(inducedAlignment1, i);
        assert(alignedPair1->strand);
        assert(pPos1 <= alignedPair1->position);
        pPos1 = alignedPair1->position;
        if (j < stList_length(inducedAlignment2)) {
            do {
                AlignedPair *alignedPair2 = stList_get(inducedAlignment2, j);
                assert(!alignedPair2->strand);
                assert(pPos2 <= alignedPair2->position);
                pPos2 = alignedPair2->position;
                if (alignedPair1->position < alignedPair2->position) {
                    if (cScore1[i] + cScore2[j] >= maxScore) {
                        maxScore = cScore1[i] + cScore2[j];
                        *cutOff1 = i + 1;
                        *cutOff2 = j;
                    }
                    break;
                } else {
                    j++;
                }
            } while (j < stList_length(inducedAlignment2));
        } else {
            if (cScore1[i] >= maxScore) {
                *cutOff1 = stList_length(inducedAlignment1);
                *cutOff2 = j;
                assert(cScore1[stList_length(inducedAlignment1) - 1] >= maxScore);
                maxScore = cScore1[stList_length(inducedAlignment1) - 1];
                break;
            }
        }
    }
    //Cleanup
    free(cScore1);
    free(cScore2);

    return maxScore;
}

void updateDeletedPairs(int64_t subsequenceIdentifier, stHash *deletedAlignedPairCounts) {
	/*
	 * Adds one to count for the given sequenceIdentifier;
	 */
    stIntTuple *i = stIntTuple_construct1(subsequenceIdentifier);
    int64_t *j = stHash_search(deletedAlignedPairCounts, i);
    if(j == NULL) {
        j = st_calloc(1, sizeof(int64_t));
        stHash_insert(deletedAlignedPairCounts, i, j);
    }
    else {
        stIntTuple_destruct(i);
    }
    (*j)++;
}

static void pruneAlignmentsP(stList *inducedAlignment, stSortedSet *endAlignment, int64_t start, int64_t end,
        stSortedSet *pairsToDelete, stHash *deletedAlignedPairCounts) {
    for (int64_t i = start; i < end; i++) {
        AlignedPair *alignedPair = stList_get(inducedAlignment, i);
        if (stSortedSet_search(endAlignment, alignedPair) != NULL) { //can be missing if we are pruning the reverse strand alignment at the same time
            assert(stSortedSet_search(endAlignment, alignedPair->reverse) != NULL);
            updateDeletedPairs(alignedPair->subsequenceIdentifier, deletedAlignedPairCounts);
            updateDeletedPairs(alignedPair->reverse->subsequenceIdentifier, deletedAlignedPairCounts);
            stSortedSet_remove(endAlignment, alignedPair);
            stSortedSet_remove(endAlignment, alignedPair->reverse);
            if (stSortedSet_search(pairsToDelete, alignedPair) == NULL) { // &&
                assert(stSortedSet_search(pairsToDelete, alignedPair->reverse) == NULL);
                stSortedSet_insert(pairsToDelete, alignedPair);
                stSortedSet_insert(pairsToDelete, alignedPair->reverse);
            } else {
                assert(stSortedSet_search(pairsToDelete, alignedPair->reverse) != NULL);
            }
        }
    }
}

static void pruneAlignments(Cap *cap, stList *inducedAlignment1, stList *inducedAlignment2, stSortedSet *endAlignment1,
        stSortedSet *endAlignment2, void *deletedAlignedPairCounts) {
    /*
     * Chooses a point along the adjacency sequence at which to filter the two alignments,
     * then filters the aligned pairs by this point.
     */
    int64_t cutOff1 = 0, cutOff2 = 0;
    getCutOff(inducedAlignment1, inducedAlignment2, &cutOff1, &cutOff2);
    stSortedSet *pairsToDelete = stSortedSet_construct2((void(*)(void *)) alignedPair_destruct);
    //Now do the actual filtering of the alignments.
    pruneAlignmentsP(inducedAlignment1, endAlignment1, cutOff1, stList_length(inducedAlignment1), pairsToDelete, deletedAlignedPairCounts);
    pruneAlignmentsP(inducedAlignment2, endAlignment2, 0, cutOff2, pairsToDelete, deletedAlignedPairCounts);
    stSortedSet_destruct(pairsToDelete);
}

void getScore(Cap *cap, stList *inducedAlignment1, stList *inducedAlignment2, stSortedSet *endAlignment1,
        stSortedSet *endAlignment2, void *capScoresFnHash) {

    int64_t i, j;
    int64_t *maxScore = st_malloc(sizeof(int64_t));
    maxScore[0] = getCutOff(inducedAlignment1, inducedAlignment2, &i, &j);
    assert(cap != NULL);
    assert(stHash_search(capScoresFnHash, cap) == NULL);
    stHash_insert(capScoresFnHash, cap, maxScore);
}

static int sortCapsFn(const void *cap1, const void *cap2, void *capScoresFnHash) {
    assert(stHash_search((stHash *)capScoresFnHash, (void *) cap1) != NULL);
    assert(stHash_search((stHash *)capScoresFnHash, (void *) cap2) != NULL);
    int64_t i = ((int64_t *) stHash_search((stHash *)capScoresFnHash, (void *) cap1))[0] - ((int64_t *) stHash_search(
            (stHash *)capScoresFnHash, (void *) cap2))[0];
    return (i > 0) ? 1 : ((i < 0) ? -1 : 0); 
}

bool isAlignedToStubSequence(AlignedPair *alignedPair, Flower *flower) {
	Cap *cap = flower_getCap(flower, alignedPair->reverse->subsequenceIdentifier);
    assert(cap != NULL);
    End *end1 = cap_getEnd(cap), *end2 = cap_getEnd(cap_getAdjacency(cap));
    assert(end1 != NULL && end2 != NULL);
    return (end_isStubEnd(end1) && end_isFree(end1)) || (end_isStubEnd(end2) && end_isFree(end2));
} 

static int64_t findFirstNonStubAlignment(Flower *flower, stList *inducedAlignment, bool reverse) {
    AlignedPair *pAlignedPair = NULL;
    int64_t j = -1;
    for (int64_t i = reverse ? stList_length(inducedAlignment) - 1 : 0; i < stList_length(inducedAlignment) && i >= 0; i
            += reverse ? -1 : 1) {
        AlignedPair *alignedPair = stList_get(inducedAlignment, i);
        assert(isAlignedToStubSequence(alignedPair->reverse, flower));
        assert(pAlignedPair == NULL || pAlignedPair->subsequenceIdentifier == alignedPair->subsequenceIdentifier);
        if (pAlignedPair == NULL || pAlignedPair->position != alignedPair->position) {
            pAlignedPair = alignedPair;
            j = i;
        }
        if(!isAlignedToStubSequence(alignedPair, flower)) {
            assert(j != -1);
            return j;
        }
    }
    return (reverse ? -1 : stList_length(inducedAlignment));
}

static void pruneStubAlignments(Cap *cap, stList *inducedAlignment1, stList *inducedAlignment2,
        stSortedSet *endAlignment1, stSortedSet *endAlignment2, void *deletedAlignedPairCounts) {
    assert(cap != NULL);
    End *end = cap_getEnd(cap);
    assert(cap_getAdjacency(cap) != NULL);
    End *adjacentEnd = cap_getEnd(cap_getAdjacency(cap));
    assert(end != NULL);
    assert(adjacentEnd != NULL);
    int64_t cutOff1 = stList_length(inducedAlignment1) - 1;
    int64_t cutOff2 = 0;
    if (end_isStubEnd(adjacentEnd) && end_isFree(adjacentEnd)) {
        cutOff1 = findFirstNonStubAlignment(end_getFlower(end), inducedAlignment1, 1);
        assert(stList_length(inducedAlignment2) == 0);
        cutOff2 = stList_length(inducedAlignment2);
    }
    if (end_isStubEnd(end) && end_isFree(end)) {
        assert(stList_length(inducedAlignment1) == 0);
        cutOff1 = -1;
        cutOff2 = findFirstNonStubAlignment(end_getFlower(end), inducedAlignment2, 0);
    }
    stSortedSet *pairsToDelete = stSortedSet_construct2((void(*)(void *)) alignedPair_destruct);
    //Now do the actual filtering of the alignments.
    pruneAlignmentsP(inducedAlignment1, endAlignment1, cutOff1 + 1, stList_length(inducedAlignment1), pairsToDelete, deletedAlignedPairCounts);
    pruneAlignmentsP(inducedAlignment2, endAlignment2, 0, cutOff2, pairsToDelete, deletedAlignedPairCounts);
    stSortedSet_destruct(pairsToDelete);
}

/*
 * Outer control functions that coordinate bar algorithm.
 */

static int makeFlowerAlignmentP(Cap *cap, stHash *endAlignments,
        void(*fn)(Cap *, stList *, stList *, stSortedSet *, stSortedSet *, void *), void *extraArg) {
    stSortedSet *endAlignment1 = stHash_search(endAlignments, end_getPositiveOrientation(cap_getEnd(cap)));
    assert(endAlignment1 != NULL);

    Cap *adjacentCap = cap_getAdjacency(cap);
    assert(adjacentCap != NULL);
    assert(cap_getSide(adjacentCap));
    assert(cap_getStrand(adjacentCap));
    adjacentCap = cap_getReverse(adjacentCap);
    stSortedSet *endAlignment2 = stHash_search(endAlignments, end_getPositiveOrientation(cap_getEnd(adjacentCap)));
    assert(endAlignment2 != NULL);

    AdjacencySequence adj1, adj2;
    {
        Cap *adjOf1 = cap_getAdjacency(cap);
        bool st1 = cap_getStrand(cap);
        adj1.string = NULL;
        adj1.subsequenceIdentifier = cap_getName(st1 ? cap : adjOf1);
        adj1.strand = st1;
        adj1.start = cap_getCoordinate(cap) + (st1 ? 1 : -1);
        adj1.length = st1 ? (cap_getCoordinate(adjOf1) - cap_getCoordinate(cap) - 1)
                          : (cap_getCoordinate(cap) - cap_getCoordinate(adjOf1) - 1);
        adj1.hasStubEnd = end_isFree(cap_getEnd(adjOf1)) && end_isStubEnd(cap_getEnd(adjOf1));

        Cap *adjOf2 = cap_getAdjacency(adjacentCap);
        bool st2 = cap_getStrand(adjacentCap);
        adj2.string = NULL;
        adj2.subsequenceIdentifier = cap_getName(st2 ? adjacentCap : adjOf2);
        adj2.strand = st2;
        adj2.start = cap_getCoordinate(adjacentCap) + (st2 ? 1 : -1);
        adj2.length = st2 ? (cap_getCoordinate(adjOf2) - cap_getCoordinate(adjacentCap) - 1)
                          : (cap_getCoordinate(adjacentCap) - cap_getCoordinate(adjOf2) - 1);
        adj2.hasStubEnd = end_isFree(cap_getEnd(adjOf2)) && end_isStubEnd(cap_getEnd(adjOf2));
    }
    assert(adj1.length == adj2.length);
    assert(adj1.subsequenceIdentifier == adj2.subsequenceIdentifier);
    assert(adj1.strand == !adj2.strand);
    assert(adj2.start == adj1.start + adj1.length - 1);

    stList *inducedAlignment1 = getInducedAlignment(endAlignment1, &adj1);
    stList *inducedAlignment2 = getInducedAlignment(endAlignment2, &adj2);
    stList_reverse(inducedAlignment2);

    fn(cap, inducedAlignment1, inducedAlignment2, endAlignment1, endAlignment2, extraArg);

    //Cleanup.
    stList_destruct(inducedAlignment1);
    stList_destruct(inducedAlignment2);
    return 1;
}

static stSortedSet *makeFlowerAlignment2(Flower *flower, stHash *endAlignments, bool pruneOutStubAlignments) {
    /*
     * Makes the alignments of the ends, in "endAlignments", consistent with one another using the bar algorithm.
     */

    //Get the subsequences in the alignment that need to be pruned.
    End *end;
    Flower_EndIterator *endIterator = flower_getEndIterator(flower);
    stHash *capScoresFnHash = stHash_construct2(NULL, free);
    stList *caps = stList_construct();
    while ((end = flower_getNextEnd(endIterator)) != NULL) {
        Cap *cap;
        End_InstanceIterator *capIterator = end_getInstanceIterator(end);
        while ((cap = end_getNext(capIterator)) != NULL) {
            if (cap_getSide(cap)) {
                cap = cap_getReverse(cap);
            }
            if (cap_getStrand(cap)) {
                if (makeFlowerAlignmentP(cap, endAlignments, getScore, capScoresFnHash)) {
                    stList_append(caps, cap);
                }
            }
        }
        end_destructInstanceIterator(capIterator);
    }
    flower_destructEndIterator(endIterator);
    assert(stHash_size(capScoresFnHash) == stList_length(caps));
    stList_sort2(caps, sortCapsFn, capScoresFnHash); //sorts the caps in ascending order according to their cut off score.

    //Now do the actual pruning
    stHash *deletedAlignedPairCounts = stHash_construct3((uint64_t (*)(const void *))stIntTuple_hashKey,
            (int (*)(const void *, const void *))stIntTuple_equalsFn, (void (*)(void *))stIntTuple_destruct, free);
    stList *freeStubCaps = stList_construct(); //Caps that we'll use when pruning the stub only ends of alignments.
    while (stList_length(caps) > 0) {
        //Pick cap with greatest number of deleted aligned pairs.
        //This biases the bar algorithm to pick cutpoints that are consistent
        //with previously selected cutpoints.
        Cap *cap = NULL;
        int64_t deletedPairsForChosenCap = 0;
        int64_t capIndex = INT64_MAX;
        for(int64_t i=0; i<stList_length(caps); i++) {
            Cap *cap2 = stList_get(caps, i);
            assert(!cap_getSide(cap2));
            stIntTuple *sequenceIdentifier = stIntTuple_construct1(cap_getName(cap_getStrand(cap2) ? cap2 : cap_getAdjacency(cap2)));
            int64_t *deletedPairsCount = stHash_search(deletedAlignedPairCounts, sequenceIdentifier);
            stIntTuple_destruct(sequenceIdentifier);
            if(cap == NULL || deletedPairsForChosenCap == 0 || (deletedPairsCount != NULL && *deletedPairsCount >= deletedPairsForChosenCap)) {
                cap = cap2;
                capIndex = i;
                if(deletedPairsCount != NULL) {
                    deletedPairsForChosenCap = *deletedPairsCount;
                }
            }
        }
        //Having chosen the cap, remove it
        assert(cap != NULL);
        stList_remove(caps, capIndex);
        //Do the filtering.
        makeFlowerAlignmentP(cap, endAlignments, pruneAlignments, deletedAlignedPairCounts);
        assert(cap_getAdjacency(cap) != NULL);
        if ((end_isFree(cap_getEnd(cap)) && end_isStubEnd(cap_getEnd(cap))) || (end_isFree(
                cap_getEnd(cap_getAdjacency(cap))) && end_isStubEnd(cap_getEnd(cap_getAdjacency(cap))))) {
            stList_append(freeStubCaps, cap);
        } 
    }
    stList_destruct(caps);
    stHash_destruct(capScoresFnHash);

    if (pruneOutStubAlignments) { //This is used to remove matches only containing stub sequences at end of an end alignment.
    	while (stList_length(freeStubCaps) > 0) {
        	makeFlowerAlignmentP(stList_pop(freeStubCaps), endAlignments, pruneStubAlignments, deletedAlignedPairCounts);
        }
    }
    stList_destruct(freeStubCaps);

    //Now convert to set of final aligned pairs to return.
    stSortedSet *sortedAlignment = stSortedSet_construct3((int(*)(const void *, const void *)) alignedPair_cmpFn,
            (void(*)(void *)) alignedPair_destruct);
    stList *endAlignmentsList = stHash_getValues(endAlignments);
    while (stList_length(endAlignmentsList) > 0) {
        stSortedSet *endAlignment = stList_pop(endAlignmentsList);
        while (stSortedSet_size(endAlignment) > 0) {
            AlignedPair *alignedPair = stSortedSet_getFirst(endAlignment);
            stSortedSet_remove(endAlignment, alignedPair);
            assert(stSortedSet_search(endAlignment, alignedPair->reverse) != NULL);
            stSortedSet_remove(endAlignment, alignedPair->reverse);
            assert(stSortedSet_search(sortedAlignment, alignedPair) == NULL);
            assert(stSortedSet_search(sortedAlignment, alignedPair->reverse) == NULL);
            stSortedSet_insert(sortedAlignment, alignedPair);
            stSortedSet_insert(sortedAlignment, alignedPair->reverse);
        }
    }
    stList_destruct(endAlignmentsList);
    stHash_destruct(endAlignments);
    stHash_destruct(deletedAlignedPairCounts);

    return sortedAlignment;
}

/*
 * Functions to decide which ends need alignments.
 */

int64_t getMaxAdjacencyLength(Flower *flower) {
    assert(flower_getGroupNumber(flower) <= 1);
    Flower_CapIterator *capIt = flower_getCapIterator(flower);
    Cap *cap;
    int64_t maxAdjacencyLength = 0;
    while ((cap = flower_getNextCap(capIt)) != NULL) {
        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(adjacentCap != NULL);
        int64_t adjacencyLength = llabs(cap_getCoordinate(adjacentCap) - cap_getCoordinate(cap)) - 1;
        assert(adjacencyLength >= 0);
        if (adjacencyLength > maxAdjacencyLength) {
            maxAdjacencyLength = adjacencyLength;
        }
    }
    flower_destructCapIterator(capIt);
    return maxAdjacencyLength;
}

End *getDominantEnd(Flower *flower) {
    //return NULL;
    assert(flower_getGroupNumber(flower) <= 1);
    Flower_EndIterator *endIt = flower_getEndIterator(flower);
    End *end;
    int64_t maxInstanceNumber = 0;
    // Get the end with the largest number of caps
    End *dominantEnd = NULL;
    while ((end = flower_getNextEnd(endIt)) != NULL) {
        if (end_getInstanceNumber(end) > maxInstanceNumber) {
            maxInstanceNumber = end_getInstanceNumber(end);
            dominantEnd = end;
        }
    }
    flower_destructEndIterator(endIt);
    if (dominantEnd == NULL) { // This will only be true if there are no ends or only ends with no caps
        return NULL;
    }
    assert(end_getOrientation(dominantEnd));
    // If the end can not be incident with all the adjacencies, return NULL
    if (end_getInstanceNumber(dominantEnd) * 2 < flower_getCapNumber(flower)) {
        return NULL;
    }
    // If the end is not incident with all the adjacencies,
    // or if both ends of an adjacency are incident with the end, creating a self loop return NULL
    Cap *cap;
    Flower_CapIterator *capIt = flower_getCapIterator(flower);
    while ((cap = flower_getNextCap(capIt)) != NULL) {
        assert(cap_getAdjacency(cap) != NULL);
        End *end1 = end_getPositiveOrientation(cap_getEnd(cap));
        End *end2 = end_getPositiveOrientation(cap_getEnd(cap_getAdjacency(cap)));
        if ((end1 != dominantEnd && end2 != dominantEnd) || (end1 == end2)) {
            flower_destructCapIterator(capIt);
            return NULL;
        }
    }
    flower_destructCapIterator(capIt);
    return dominantEnd;
}

static stSortedSet *getEndsToAlign(Flower *flower, int64_t maxSequenceLength) {
    /*
     * Gets a set of the ends that we need to construct actual alignments for.
     */
    stSortedSet *endsToAlign = stSortedSet_construct();
    End *dominantEnd = getDominantEnd(flower); //an end to which all adjacencies are incident
    // Aligning only the dominant end is a saving only if it loses nothing.  Its alignment reaches
    // maxSequenceLength into each adjacency, from its own side, where aligning every end reaches
    // that far from both sides -- so an adjacency longer than maxSequenceLength (this used to allow
    // twice that) would have its far part left unaligned.  The poa path makes the same test.
    if (dominantEnd != NULL && getMaxAdjacencyLength(flower) <= maxSequenceLength) {
        stSortedSet_insert(endsToAlign, dominantEnd);
    } else {
        End *end;
        Flower_EndIterator *endIterator = flower_getEndIterator(flower);
        while ((end = flower_getNextEnd(endIterator)) != NULL) {
            stSortedSet_insert(endsToAlign, end);
        }
        flower_destructEndIterator(endIterator);
    }
    return endsToAlign;
}

/*
 * Functions that either create end alignments or load end alignments into memory from disk, and which
 * then call the makeFlowerAlignment2 consistency generating function.
 */

static void computeMissingEndAlignments(StateMachine *sM, Flower *flower, stHash *endAlignments, int64_t spanningTrees,
        int64_t maxSequenceLength, bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    /*
     * Creates end alignments for the ends that
     * do not have an alignment in the "endAlignments" hash, only creating
     * non-trivial end alignments for those specified by "getEndsToAlign".
     */
    //Make the end alignments, representing each as an adjacency alignment.
    stSortedSet *endsToAlign = getEndsToAlign(flower, maxSequenceLength);
    End *end;
    Flower_EndIterator *endIterator = flower_getEndIterator(flower);
    while ((end = flower_getNextEnd(endIterator)) != NULL) {
        if (stHash_search(endAlignments, end) == NULL) {
            if (stSortedSet_search(endsToAlign, end) != NULL) {
                stHash_insert(
                        endAlignments,
                        end,
                        makeEndAlignment(sM, end, spanningTrees, maxSequenceLength,
                                useProgressiveMerging, gapGamma,
                                pairwiseAlignmentBandingParameters));
            } else {
                stHash_insert(endAlignments, end, stSortedSet_construct());
            }
        }
    }
    flower_destructEndIterator(endIterator);
    stSortedSet_destruct(endsToAlign);
}

stSortedSet *makeFlowerAlignment(StateMachine *sM, Flower *flower, int64_t spanningTrees, int64_t maxSequenceLength,
        bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters, bool pruneOutStubAlignments) {
    stHash *endAlignments = stHash_construct2(NULL, (void(*)(void *)) stSortedSet_destruct);
    computeMissingEndAlignments(sM, flower, endAlignments, spanningTrees, maxSequenceLength,
            useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);
    return makeFlowerAlignment2(flower, endAlignments, pruneOutStubAlignments);
}

static void loadEndAlignments(Flower *flower, stHash *endAlignments, stList *listOfEndAlignments) {
    /*
     * Load alignments from given list of files and add them to the "endAlignments" hash.
     */
    for (int64_t i = 0; i < stList_length(listOfEndAlignments); i++) {
        End *end;
        FILE *fileHandle = fopen(stList_get(listOfEndAlignments, i), "r");
        stSortedSet *alignment;
        while((alignment = loadEndAlignmentFromDisk(flower, fileHandle, &end)) != NULL) {
            assert(stHash_search(endAlignments, end) == NULL);
            stHash_insert(endAlignments, end, alignment);
        }
        fclose(fileHandle);
    }
}

stSortedSet *getEndsToAlignForBar(Flower *flower, int64_t maxSequenceLength) {
    return getEndsToAlign(flower, maxSequenceLength);
}

stSortedSet *makeFlowerAlignmentWithPrecomputed(StateMachine *sM, Flower *flower, stHash *precomputedEndAlignments,
        int64_t spanningTrees, int64_t maxSequenceLength, bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters, bool pruneOutStubAlignments) {
    stHash *endAlignments = precomputedEndAlignments != NULL
            ? precomputedEndAlignments
            : stHash_construct2(NULL, (void(*)(void *)) stSortedSet_destruct);
    computeMissingEndAlignments(sM, flower, endAlignments, spanningTrees, maxSequenceLength,
            useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);
    return makeFlowerAlignment2(flower, endAlignments, pruneOutStubAlignments);
}

stSortedSet *makeFlowerAlignment3(StateMachine *sM, Flower *flower, stList *listOfEndAlignmentFiles, int64_t spanningTrees,
        int64_t maxSequenceLength, bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters, bool pruneOutStubAlignments) {
    stHash *endAlignments = stHash_construct2(NULL, (void(*)(void *)) stSortedSet_destruct);
    if(listOfEndAlignmentFiles != NULL) {
        loadEndAlignments(flower, endAlignments, listOfEndAlignmentFiles);
    }
    computeMissingEndAlignments(sM, flower, endAlignments, spanningTrees, maxSequenceLength,
            useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);
    return makeFlowerAlignment2(flower, endAlignments, pruneOutStubAlignments);
}

/*
 * Functions for calculating large end alignments that should be computed separately for parallelism.
 */

int64_t getTotalAdjacencyLength(End *end) {
    /*
     * Gets the total length of unaligned sequences on adjacencies
     * incident with the instances of the end.
     */
    End_InstanceIterator *capIt = end_getInstanceIterator(end);
    Cap *cap;
    int64_t totalAdjacencyLength = 0;
    while ((cap = end_getNext(capIt)) != NULL) {
        Cap *adjacentCap = cap_getAdjacency(cap);
        assert(adjacentCap != NULL);
        totalAdjacencyLength += llabs(cap_getCoordinate(adjacentCap) - cap_getCoordinate(cap)) - 1;
    }
    end_destructInstanceIterator(capIt);
    return totalAdjacencyLength;
}

stSortedSet *getEndsToAlignSeparately(Flower *flower, int64_t maxSequenceLength, int64_t largeEndSize) {
    /*
     * Picks a set of end alignments that contain more than "largeEndSize" bases and, if there are more
     * than 2 of them, returns them in a set.
     */
    stSortedSet *endsToAlign = getEndsToAlign(flower, maxSequenceLength);
    stSortedSetIterator *it = stSortedSet_getIterator(endsToAlign);
    End *end;
    stSortedSet *largeEndsToAlign = stSortedSet_construct();
    while ((end = stSortedSet_getNext(it)) != NULL) {
        if (getTotalAdjacencyLength(end) >= largeEndSize) {
            stSortedSet_insert(largeEndsToAlign, end);
        }
    }
    stSortedSet_destruct(endsToAlign);
    if (stSortedSet_size(largeEndsToAlign) <= 1) {
        stSortedSet_destruct(largeEndsToAlign);
        return stSortedSet_construct();
    }
    return largeEndsToAlign;
}

/* ============================================================================
 * Phase 2: Zero-RB-Tree, Zero-DNA-Copy Flat Flower Alignment (100% Mode 1A Exact)
 * ============================================================================ */

typedef struct {
    int64_t sI;
    int64_t start;
    int64_t length;
    uint8_t strand;
} RcAdjMeta;

static inline RcAdjMeta rcAdjMeta_fromCap(Cap *cap) {
    Cap *adj = cap_getAdjacency(cap);
    assert(adj != NULL && !cap_getSide(cap));
    RcAdjMeta m;
    bool st = cap_getStrand(cap);
    m.sI     = cap_getName(st ? cap : adj);
    m.strand = st ? 1u : 0u;
    m.start  = cap_getCoordinate(cap) + (st ? 1 : -1);
    m.length = st ? (cap_getCoordinate(adj) - cap_getCoordinate(cap) - 1)
                  : (cap_getCoordinate(cap) - cap_getCoordinate(adj) - 1);
    assert(m.length >= 0);
    return m;
}

static inline bool rcFlatPair_lessLocal(const RcFlatPair *a, const RcFlatPair *b) {
    if (a->sI1 != b->sI1) return a->sI1 < b->sI1;
    if (a->p1  != b->p1)  return a->p1  < b->p1;
    if (a->st1 != b->st1) return a->st1 < b->st1;
    if (a->sI2 != b->sI2) return a->sI2 < b->sI2;
    if (a->p2  != b->p2)  return a->p2  < b->p2;
    return a->st2 < b->st2;
}

static inline size_t rcFlatAln_lowerBound(const RcFlatPair *pairs, size_t n, int64_t sI, int64_t pos) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1);
        const RcFlatPair *p = &pairs[mid];
        if (p->sI1 < sI || (p->sI1 == sI && p->p1 < pos)) {
            lo = mid + 1u;
        } else {
            hi = mid;
        }
    }
    return lo;
}

typedef struct {
    uint32_t *data;
    size_t    len;
    size_t    cap;
    bool      heap;
} RcU32Buf;

static inline void rcU32Buf_init(RcU32Buf *b, uint32_t *stackBuf, size_t stackCap) {
    b->data = stackBuf;
    b->len  = 0;
    b->cap  = stackCap;
    b->heap = false;
}

static inline void rcU32Buf_free(RcU32Buf *b) {
    if (b->heap) free(b->data);
}

static inline void rcU32Buf_push(RcU32Buf *b, uint32_t v) {
    if (b->len == b->cap) {
        size_t nc = b->cap * 2u;
        uint32_t *nb = (uint32_t *)st_malloc(nc * sizeof(uint32_t));
        memcpy(nb, b->data, b->len * sizeof(uint32_t));
        if (b->heap) free(b->data);
        b->data = nb;
        b->cap  = nc;
        b->heap = true;
    }
    b->data[b->len++] = v;
}

/* Collects live indices matching getInducedAlignment (and already reversed when m->strand == 0!). */
static void rcFlatAln_getInduced(const RcFlatEndAln *aln, const RcAdjMeta *m, RcU32Buf *out) {
    out->len = 0;
    if (aln == NULL || aln->len == 0 || m->length <= 0) return;
    int64_t pMin, pMax;
    if (m->strand) {
        pMin = m->start;
        pMax = m->start + m->length - 1;
    } else {
        pMin = m->start - m->length + 1;
        pMax = m->start;
    }
    const RcFlatPair *pairs = aln->pairs;
    const uint8_t    *del   = aln->deleted;
    const size_t      n     = aln->len;
    const int64_t     sI    = m->sI;
    const uint8_t     st    = m->strand;
    size_t k = rcFlatAln_lowerBound(pairs, n, sI, pMin);
    if (del == NULL) {
        for (; k < n; k++) {
            if (pairs[k].sI1 != sI || pairs[k].p1 > pMax) break;
            if (pairs[k].st1 == st) rcU32Buf_push(out, (uint32_t)k);
        }
    } else {
        for (; k < n; k++) {
            if (pairs[k].sI1 != sI || pairs[k].p1 > pMax) break;
            if (pairs[k].st1 == st && !del[pairs[k].pairId]) rcU32Buf_push(out, (uint32_t)k);
        }
    }
}

static int64_t getCutOffFlat(const RcFlatEndAln *aln1, const uint32_t *ind1, size_t n1,
                             const RcFlatEndAln *aln2, const uint32_t *ind2, size_t n2,
                             int64_t *cutOff1, int64_t *cutOff2) {
    *cutOff1 = 0;
    *cutOff2 = 0;
    if (n1 == 0 && n2 == 0) return -1;

    int64_t s1Stack[256], s2Stack[256];
    int64_t *cScore1 = (n1 <= 256u) ? s1Stack : (int64_t *)st_malloc(n1 * sizeof(int64_t));
    int64_t *cScore2 = (n2 <= 256u) ? s2Stack : (int64_t *)st_malloc(n2 * sizeof(int64_t));

    if (n1 > 0) {
        const RcFlatPair *p1 = aln1->pairs;
        int64_t tot = 0;
        for (size_t i = 0; i < n1; i++) {
            tot += p1[ind1[i]].score;
            cScore1[i] = tot;
        }
    }
    if (n2 > 0) {
        const RcFlatPair *p2 = aln2->pairs;
        int64_t tot = 0;
        for (size_t i = n2; i-- > 0;) {
            tot += p2[ind2[i]].score;
            cScore2[i] = tot;
        }
    }

    int64_t maxScore = (n2 > 0) ? cScore2[0] : -1;
    size_t j = 0;
    const RcFlatPair *p1 = aln1 ? aln1->pairs : NULL;
    const RcFlatPair *p2 = aln2 ? aln2->pairs : NULL;
    for (size_t i = 0; i < n1; i++) {
        int64_t pos1 = p1[ind1[i]].p1;
        if (j < n2) {
            do {
                int64_t pos2 = p2[ind2[j]].p1;
                if (pos1 < pos2) {
                    if (cScore1[i] + cScore2[j] >= maxScore) {
                        maxScore = cScore1[i] + cScore2[j];
                        *cutOff1 = (int64_t)(i + 1u);
                        *cutOff2 = (int64_t)j;
                    }
                    break;
                } else {
                    j++;
                }
            } while (j < n2);
        } else {
            if (cScore1[i] >= maxScore) {
                *cutOff1 = (int64_t)n1;
                *cutOff2 = (int64_t)j;
                maxScore = cScore1[n1 - 1u];
                break;
            }
        }
    }

    if (n1 > 256u) free(cScore1);
    if (n2 > 256u) free(cScore2);
    return maxScore;
}

typedef struct {
    End          *end;
    RcFlatEndAln *aln;
} RcEndSlot;

static int rcEndSlot_cmpPtr(const void *a, const void *b) {
    uintptr_t pa = (uintptr_t)((const RcEndSlot *)a)->end;
    uintptr_t pb = (uintptr_t)((const RcEndSlot *)b)->end;
    return (pa < pb) ? -1 : ((pa > pb) ? 1 : 0);
}

static inline RcFlatEndAln *rcEndSlots_find(const RcEndSlot *slots, int64_t nSlots, bool sorted, End *e) {
    if (!sorted) {
        for (int64_t i = 0; i < nSlots; i++) {
            if (slots[i].end == e) return slots[i].aln;
        }
        return NULL;
    }
    uintptr_t key = (uintptr_t)e;
    int64_t lo = 0, hi = nSlots;
    while (lo < hi) {
        int64_t mid = lo + ((hi - lo) >> 1);
        uintptr_t pm = (uintptr_t)slots[mid].end;
        if (pm < key) lo = mid + 1;
        else if (pm > key) hi = mid;
        else return slots[mid].aln;
    }
    return NULL;
}

typedef struct {
    Cap          *cap;
    int64_t       sI;
    int64_t       score;
    int64_t       origIdx;
    int64_t       deletedCount;
    RcFlatEndAln *aln1;
    RcFlatEndAln *aln2;
    RcAdjMeta     m1;
    RcAdjMeta     m2;
} RcBarCapItem;

typedef struct {
    int64_t sI;
    int64_t capIdx;
} RcCapSeqMap;

static int rcBarCapItem_cmpStable(const void *a, const void *b) {
    const RcBarCapItem *ca = (const RcBarCapItem *)a;
    const RcBarCapItem *cb = (const RcBarCapItem *)b;
    if (ca->score != cb->score) return (ca->score > cb->score) ? 1 : -1;
    return (ca->origIdx > cb->origIdx) ? 1 : ((ca->origIdx < cb->origIdx) ? -1 : 0);
}

static int rcCapSeqMap_cmp(const void *a, const void *b) {
    int64_t sa = ((const RcCapSeqMap *)a)->sI;
    int64_t sb = ((const RcCapSeqMap *)b)->sI;
    return (sa < sb) ? -1 : ((sa > sb) ? 1 : 0);
}

static inline void rcBumpDeletedCount(int64_t sI, RcBarCapItem *caps, int64_t nCaps,
                                      const RcCapSeqMap *seqMap) {
    if (seqMap == NULL) {
        for (int64_t i = 0; i < nCaps; i++) {
            if (caps[i].sI == sI) {
                caps[i].deletedCount++;
                return;
            }
        }
    } else {
        int64_t lo = 0, hi = nCaps;
        while (lo < hi) {
            int64_t mid = lo + ((hi - lo) >> 1);
            int64_t sm = seqMap[mid].sI;
            if (sm < sI) lo = mid + 1;
            else if (sm > sI) hi = mid;
            else {
                caps[seqMap[mid].capIdx].deletedCount++;
                return;
            }
        }
    }
}

static void pruneFlatRange(RcFlatEndAln *aln, const uint32_t *ind, int64_t start, int64_t end,
                           RcBarCapItem *caps, int64_t nCaps, const RcCapSeqMap *seqMap) {
    if (aln == NULL || start >= end) return;
    if (aln->deleted == NULL) {
        aln->deleted = (uint8_t *)st_calloc(aln->numPairs, sizeof(uint8_t));
    }
    uint8_t *del = aln->deleted;
    const RcFlatPair *pairs = aln->pairs;
    for (int64_t i = start; i < end; i++) {
        const RcFlatPair *fp = &pairs[ind[i]];
        if (!del[fp->pairId]) {
            del[fp->pairId] = 1u;
            if (caps != NULL) {
                rcBumpDeletedCount(fp->sI1, caps, nCaps, seqMap);
                rcBumpDeletedCount(fp->sI2, caps, nCaps, seqMap);
            }
        }
    }
}

static inline bool isAlignedToStubSeqFlat(int64_t revSeqId, Flower *flower) {
    Cap *cap = flower_getCap(flower, revSeqId);
    assert(cap != NULL);
    End *end1 = cap_getEnd(cap), *end2 = cap_getEnd(cap_getAdjacency(cap));
    return (end_isStubEnd(end1) && end_isFree(end1)) || (end_isStubEnd(end2) && end_isFree(end2));
}

static int64_t findFirstNonStubFlat(Flower *flower, const RcFlatEndAln *aln,
                                    const uint32_t *ind, int64_t n, bool reverse) {
    bool hasPrev = false;
    int64_t prevPos = 0;
    int64_t j = -1;
    const RcFlatPair *pairs = aln ? aln->pairs : NULL;
    for (int64_t i = reverse ? (n - 1) : 0; i < n && i >= 0; i += reverse ? -1 : 1) {
        const RcFlatPair *fp = &pairs[ind[i]];
        if (!hasPrev || prevPos != fp->p1) {
            hasPrev = true;
            prevPos = fp->p1;
            j = i;
        }
        if (!isAlignedToStubSeqFlat(fp->sI2, flower)) {
            assert(j != -1);
            return j;
        }
    }
    return reverse ? -1 : n;
}

RcFlatEndAln *makeFlowerAlignmentFlat(StateMachine *sM, Flower *flower,
        End *const *preEnds, RcFlatEndAln **preAlns, int64_t nPre, bool preComplete,
        int64_t spanningTrees, int64_t maxSequenceLength, bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters, bool pruneOutStubAlignments) {
    /* 1. Build flat End -> RcFlatEndAln slot map (zero stHash!) */
    int64_t nEnds = flower_getEndNumber(flower);
    if (nEnds <= 0) return NULL;

    RcEndSlot slotStack[32];
    int64_t slotCap = preComplete ? (nPre > 0 ? nPre : 1) : nEnds;
    RcEndSlot *slots = (slotCap <= 32) ? slotStack : (RcEndSlot *)st_malloc((size_t)slotCap * sizeof(RcEndSlot));
    int64_t nSlots = 0;

    if (preComplete) {
        for (int64_t i = 0; i < nPre; i++) {
            if (preAlns[i] != NULL) {
                slots[nSlots].end = preEnds[i];
                slots[nSlots].aln = preAlns[i];
                preAlns[i] = NULL; /* ownership transferred */
                nSlots++;
            }
        }
    } else {
        stSortedSet *endsToAlign = getEndsToAlign(flower, maxSequenceLength);
        Flower_EndIterator *endIt = flower_getEndIterator(flower);
        End *end;
        while ((end = flower_getNextEnd(endIt)) != NULL) {
            RcFlatEndAln *found = NULL;
            bool wasPre = false;
            for (int64_t i = 0; i < nPre; i++) {
                if (preEnds[i] == end) {
                    found = preAlns[i];
                    preAlns[i] = NULL;
                    wasPre = true;
                    break;
                }
            }
            if (!wasPre && stSortedSet_search(endsToAlign, end) != NULL) {
                found = makeEndAlignmentFlat(sM, end, spanningTrees, maxSequenceLength,
                                             useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);
            }
            if (found != NULL) {
                slots[nSlots].end = end;
                slots[nSlots].aln = found;
                nSlots++;
            }
        }
        flower_destructEndIterator(endIt);
        stSortedSet_destruct(endsToAlign);
    }

    if (nSlots == 0) {
        if (slotCap > 32) free(slots);
        return NULL;
    }

    bool slotsSorted = false;
    if (nSlots > 16) {
        qsort(slots, (size_t)nSlots, sizeof(RcEndSlot), rcEndSlot_cmpPtr);
        slotsSorted = true;
    }

    /* 2. Collect positive-strand caps and compute cutoff scores (zero AdjacencySequence string allocs!) */
    int64_t capMax = flower_getCapNumber(flower);
    RcBarCapItem capStack[64];
    RcBarCapItem *caps = (capMax <= 64) ? capStack : (RcBarCapItem *)st_malloc((size_t)(capMax > 0 ? capMax : 1) * sizeof(RcBarCapItem));
    int64_t nCaps = 0;

    uint32_t ind1Stack[256], ind2Stack[256];
    RcU32Buf ind1, ind2;
    rcU32Buf_init(&ind1, ind1Stack, 256u);
    rcU32Buf_init(&ind2, ind2Stack, 256u);

    Flower_EndIterator *endIt = flower_getEndIterator(flower);
    End *end;
    while ((end = flower_getNextEnd(endIt)) != NULL) {
        Cap *cap;
        End_InstanceIterator *capIt = end_getInstanceIterator(end);
        while ((cap = end_getNext(capIt)) != NULL) {
            if (cap_getSide(cap)) cap = cap_getReverse(cap);
            if (cap_getStrand(cap)) {
                Cap *adjCap = cap_getReverse(cap_getAdjacency(cap));
                RcFlatEndAln *a1 = rcEndSlots_find(slots, nSlots, slotsSorted, end_getPositiveOrientation(cap_getEnd(cap)));
                RcFlatEndAln *a2 = rcEndSlots_find(slots, nSlots, slotsSorted, end_getPositiveOrientation(cap_getEnd(adjCap)));
                RcAdjMeta m1 = rcAdjMeta_fromCap(cap);
                RcAdjMeta m2 = rcAdjMeta_fromCap(adjCap);
                rcFlatAln_getInduced(a1, &m1, &ind1);
                rcFlatAln_getInduced(a2, &m2, &ind2);
                int64_t c1 = 0, c2 = 0;
                int64_t sc = getCutOffFlat(a1, ind1.data, ind1.len, a2, ind2.data, ind2.len, &c1, &c2);
                RcBarCapItem *it = &caps[nCaps];
                it->cap          = cap;
                it->sI           = m1.sI;
                it->score        = sc;
                it->origIdx      = nCaps;
                it->deletedCount = 0;
                it->aln1         = a1;
                it->aln2         = a2;
                it->m1           = m1;
                it->m2           = m2;
                nCaps++;
            }
        }
        end_destructInstanceIterator(capIt);
    }
    flower_destructEndIterator(endIt);

    if (nCaps > 1) {
        qsort(caps, (size_t)nCaps, sizeof(RcBarCapItem), rcBarCapItem_cmpStable);
    }

    RcCapSeqMap *seqMap = NULL;
    if (nCaps > 32) {
        seqMap = (RcCapSeqMap *)st_malloc((size_t)nCaps * sizeof(RcCapSeqMap));
        for (int64_t i = 0; i < nCaps; i++) {
            seqMap[i].sI     = caps[i].sI;
            seqMap[i].capIdx = i;
        }
        qsort(seqMap, (size_t)nCaps, sizeof(RcCapSeqMap), rcCapSeqMap_cmp);
    }

    int64_t actStack[64], stubStack[64];
    int64_t *activeIdx   = (nCaps <= 64) ? actStack  : (int64_t *)st_malloc((size_t)nCaps * sizeof(int64_t));
    int64_t *freeStubIdx = (nCaps <= 64) ? stubStack : (int64_t *)st_malloc((size_t)nCaps * sizeof(int64_t));
    for (int64_t i = 0; i < nCaps; i++) activeIdx[i] = i;
    int64_t rem = nCaps;
    int64_t nFreeStub = 0;

    /* 3. Exact BAR greedy pruning loop (bit-exact cap selection & tie-breaking) */
    while (rem > 0) {
        int64_t chosenPos = -1;
        int64_t bestDel   = 0;
        for (int64_t pos = 0; pos < rem; pos++) {
            int64_t ci = activeIdx[pos];
            int64_t dc = caps[ci].deletedCount;
            if (chosenPos < 0 || bestDel == 0 || (dc > 0 && dc >= bestDel)) {
                chosenPos = pos;
                if (dc > 0) bestDel = dc;
            }
        }
        int64_t ci = activeIdx[chosenPos];
        if (chosenPos + 1 < rem) {
            memmove(&activeIdx[chosenPos], &activeIdx[chosenPos + 1], (size_t)(rem - 1 - chosenPos) * sizeof(int64_t));
        }
        rem--;

        RcBarCapItem *it = &caps[ci];
        if (it->aln1 != NULL || it->aln2 != NULL) {
            rcFlatAln_getInduced(it->aln1, &it->m1, &ind1);
            rcFlatAln_getInduced(it->aln2, &it->m2, &ind2);
            int64_t cutOff1 = 0, cutOff2 = 0;
            getCutOffFlat(it->aln1, ind1.data, ind1.len, it->aln2, ind2.data, ind2.len, &cutOff1, &cutOff2);
            if ((size_t)cutOff1 < ind1.len) {
                pruneFlatRange(it->aln1, ind1.data, cutOff1, (int64_t)ind1.len, caps, nCaps, seqMap);
            }
            if (cutOff2 > 0) {
                pruneFlatRange(it->aln2, ind2.data, 0, cutOff2, caps, nCaps, seqMap);
            }
        }
        End *e1 = cap_getEnd(it->cap);
        End *e2 = cap_getEnd(cap_getAdjacency(it->cap));
        if ((end_isFree(e1) && end_isStubEnd(e1)) || (end_isFree(e2) && end_isStubEnd(e2))) {
            freeStubIdx[nFreeStub++] = ci;
        }
    }

    if (pruneOutStubAlignments) {
        while (nFreeStub > 0) {
            int64_t ci = freeStubIdx[--nFreeStub];
            RcBarCapItem *it = &caps[ci];
            if (it->aln1 == NULL && it->aln2 == NULL) continue;
            rcFlatAln_getInduced(it->aln1, &it->m1, &ind1);
            rcFlatAln_getInduced(it->aln2, &it->m2, &ind2);
            End *e1 = cap_getEnd(it->cap);
            End *e2 = cap_getEnd(cap_getAdjacency(it->cap));
            int64_t cutOff1 = (int64_t)ind1.len - 1;
            int64_t cutOff2 = 0;
            if (end_isStubEnd(e2) && end_isFree(e2)) {
                cutOff1 = findFirstNonStubFlat(flower, it->aln1, ind1.data, (int64_t)ind1.len, true);
                cutOff2 = (int64_t)ind2.len;
            }
            if (end_isStubEnd(e1) && end_isFree(e1)) {
                cutOff1 = -1;
                cutOff2 = findFirstNonStubFlat(flower, it->aln2, ind2.data, (int64_t)ind2.len, false);
            }
            if (cutOff1 + 1 < (int64_t)ind1.len) {
                pruneFlatRange(it->aln1, ind1.data, cutOff1 + 1, (int64_t)ind1.len, NULL, 0, NULL);
            }
            if (cutOff2 > 0) {
                pruneFlatRange(it->aln2, ind2.data, 0, cutOff2, NULL, 0, NULL);
            }
        }
    }

    rcU32Buf_free(&ind1);
    rcU32Buf_free(&ind2);
    free(seqMap);
    if (nCaps > 64) {
        free(activeIdx);
        free(freeStubIdx);
    }
    if (capMax > 64) free(caps);

    /* 4. Merge surviving pairs into single sorted RcFlatEndAln (zero copy when 1 end!) */
    RcFlatEndAln *result = NULL;
    if (nSlots == 1) {
        result = slots[0].aln;
    } else if (nSlots == 2) {
        RcFlatEndAln *a = slots[0].aln;
        RcFlatEndAln *b = slots[1].aln;
        size_t liveA = 0, liveB = 0;
        if (a->deleted == NULL) liveA = a->len;
        else { for (size_t i = 0; i < a->len; i++) if (!a->deleted[a->pairs[i].pairId]) liveA++; }
        if (b->deleted == NULL) liveB = b->len;
        else { for (size_t i = 0; i < b->len; i++) if (!b->deleted[b->pairs[i].pairId]) liveB++; }
        if (liveA == 0 && liveB == 0) {
            rcFlatEndAln_destruct(a);
            rcFlatEndAln_destruct(b);
            result = NULL;
        } else if (liveB == 0) {
            rcFlatEndAln_destruct(b);
            result = a;
        } else if (liveA == 0) {
            rcFlatEndAln_destruct(a);
            result = b;
        } else {
            /* Linear O(N) 2-way merge of two already-sorted arrays! */
            result = (RcFlatEndAln *)st_malloc(sizeof(RcFlatEndAln));
            result->len      = liveA + liveB;
            result->numPairs = result->len >> 1;
            result->deleted  = NULL;
            result->pairs    = (RcFlatPair *)st_malloc(result->len * sizeof(RcFlatPair));
            size_t ia = 0, ib = 0, w = 0;
            const RcFlatPair *pa = a->pairs, *pb = b->pairs;
            const uint8_t *da = a->deleted, *db = b->deleted;
            for (;;) {
                while (ia < a->len && da && da[pa[ia].pairId]) ia++;
                while (ib < b->len && db && db[pb[ib].pairId]) ib++;
                if (ia >= a->len || ib >= b->len) break;
                if (rcFlatPair_lessLocal(&pa[ia], &pb[ib])) {
                    result->pairs[w++] = pa[ia++];
                } else {
                    result->pairs[w++] = pb[ib++];
                }
            }
            while (ia < a->len) { if (!da || !da[pa[ia].pairId]) result->pairs[w++] = pa[ia]; ia++; }
            while (ib < b->len) { if (!db || !db[pb[ib].pairId]) result->pairs[w++] = pb[ib]; ib++; }
            assert(w == result->len);
            rcFlatEndAln_destruct(a);
            rcFlatEndAln_destruct(b);
        }
    } else {
        size_t totalLive = 0;
        for (int64_t s = 0; s < nSlots; s++) {
            RcFlatEndAln *a = slots[s].aln;
            if (a->deleted == NULL) totalLive += a->len;
            else { for (size_t i = 0; i < a->len; i++) if (!a->deleted[a->pairs[i].pairId]) totalLive++; }
        }
        if (totalLive > 0) {
            result = (RcFlatEndAln *)st_malloc(sizeof(RcFlatEndAln));
            result->len      = totalLive;
            result->numPairs = totalLive >> 1;
            result->deleted  = NULL;
            result->pairs    = (RcFlatPair *)st_malloc(totalLive * sizeof(RcFlatPair));
            size_t w = 0;
            for (int64_t s = 0; s < nSlots; s++) {
                RcFlatEndAln *a = slots[s].aln;
                if (a->deleted == NULL) {
                    memcpy(result->pairs + w, a->pairs, a->len * sizeof(RcFlatPair));
                    w += a->len;
                } else {
                    for (size_t i = 0; i < a->len; i++) {
                        if (!a->deleted[a->pairs[i].pairId]) result->pairs[w++] = a->pairs[i];
                    }
                }
                rcFlatEndAln_destruct(a);
            }
            assert(w == totalLive);
            rcFlatPair_sort(result->pairs, result->len);
        } else {
            for (int64_t s = 0; s < nSlots; s++) rcFlatEndAln_destruct(slots[s].aln);
        }
    }

    if (slotCap > 32) free(slots);
    return result;
}
