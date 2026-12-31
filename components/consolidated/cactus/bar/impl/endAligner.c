/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include "endAligner.h"
#include "multipleAligner.h"
#include "adjacencySequences.h"
#include "pairwiseAligner.h"

AlignedPair *alignedPair_construct(int64_t subsequenceIdentifier1, int64_t position1, bool strand1,
        int64_t subsequenceIdentifier2, int64_t position2, bool strand2, int64_t score, int64_t rScore) {
    AlignedPair *alignedPair = st_malloc(sizeof(AlignedPair));
    alignedPair->subsequenceIdentifier = subsequenceIdentifier1;
    alignedPair->position = position1;
    alignedPair->strand = strand1;

    alignedPair->reverse = st_malloc(sizeof(AlignedPair));
    alignedPair->reverse->reverse = alignedPair;

    alignedPair->reverse->subsequenceIdentifier = subsequenceIdentifier2;
    alignedPair->reverse->position = position2;
    alignedPair->reverse->strand = strand2;

    alignedPair->score = score;
    alignedPair->reverse->score = rScore;

    return alignedPair;
}

void alignedPair_destruct(AlignedPair *alignedPair) {
    free(alignedPair); //We assume the reverse will be free independently.
}

static int alignedPair_cmpFnP(const AlignedPair *alignedPair1, const AlignedPair *alignedPair2) {
    int i = cactusMisc_nameCompare(alignedPair1->subsequenceIdentifier, alignedPair2->subsequenceIdentifier);
    if(i == 0) {
        i = alignedPair1->position > alignedPair2->position ? 1 : (alignedPair1->position < alignedPair2->position ? -1 : 0);
        if(i == 0) {
            i = alignedPair1->strand == alignedPair2->strand ? 0 : (alignedPair1->strand ? 1 : -1);
        }
    }
    return i;
}

int alignedPair_cmpFn(const AlignedPair *alignedPair1, const AlignedPair *alignedPair2) {
    int i = alignedPair_cmpFnP(alignedPair1, alignedPair2);
    if(i == 0) {
        i = alignedPair_cmpFnP(alignedPair1->reverse, alignedPair2->reverse);
    }
    return i;
}

stSortedSet *makeEndAlignment(StateMachine *sM, End *end, int64_t spanningTrees, int64_t maxSequenceLength,
        bool useProgressiveMerging, float gapGamma,
        PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    //Make an alignment of the sequences in the ends

    //Get the adjacency sequences to be aligned.
    Cap *cap;
    End_InstanceIterator *it = end_getInstanceIterator(end);
    stList *sequences = stList_construct3(0, (void (*)(void *))adjacencySequence_destruct);
    stList *seqFrags = stList_construct3(0, (void (*)(void *))seqFrag_destruct);
    stHash *endInstanceNumbers = stHash_construct2(NULL, free);
    while((cap = end_getNext(it)) != NULL) {
        if(cap_getSide(cap)) {
            cap = cap_getReverse(cap);
        }
        AdjacencySequence *adjacencySequence = adjacencySequence_construct(cap, maxSequenceLength);
        stList_append(sequences, adjacencySequence);
        assert(cap_getAdjacency(cap) != NULL);
        End *otherEnd = end_getPositiveOrientation(cap_getEnd(cap_getAdjacency(cap)));
        stList_append(seqFrags, seqFrag_construct(adjacencySequence->string, 0, end_getName(otherEnd)));
        //Increase count of seqfrags with a given end.
        int64_t *c = stHash_search(endInstanceNumbers, otherEnd);
        if(c == NULL) {
            c = st_calloc(1, sizeof(int64_t));
            assert(*c == 0);
            stHash_insert(endInstanceNumbers, otherEnd, c);
        }
        (*c)++;
    }
    end_destructInstanceIterator(it);

    //Get the alignment.
    MultipleAlignment *mA  = makeAlignment(sM, seqFrags, spanningTrees, 100000000, useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);

    //Build an array of weights to reweight pairs in the alignment.
    int64_t *pairwiseAlignmentsPerSequenceNonCommonEnds = st_calloc(stList_length(seqFrags), sizeof(int64_t));
    int64_t *pairwiseAlignmentsPerSequenceCommonEnds = st_calloc(stList_length(seqFrags), sizeof(int64_t));
    //First build array on number of pairwise alignments to each sequence, distinguishing alignments between sequences sharing
    //common ends.
    for(int64_t i=0; i<stList_length(mA->chosenPairwiseAlignments); i++) {
        stIntTuple *pairwiseAlignment = stList_get(mA->chosenPairwiseAlignments, i);
        int64_t seq1 = stIntTuple_get(pairwiseAlignment, 1);
        int64_t seq2 = stIntTuple_get(pairwiseAlignment, 2);
        assert(seq1 != seq2);
        SeqFrag *seqFrag1 = stList_get(seqFrags, seq1);
        SeqFrag *seqFrag2 = stList_get(seqFrags, seq2);
        int64_t *pairwiseAlignmentsPerSequence = seqFrag1->rightEndId == seqFrag2->rightEndId
                ? pairwiseAlignmentsPerSequenceCommonEnds : pairwiseAlignmentsPerSequenceNonCommonEnds;
        pairwiseAlignmentsPerSequence[seq1]++;
        pairwiseAlignmentsPerSequence[seq2]++;
    }
    //Now calculate score adjustments.
    double *scoreAdjustmentsNonCommonEnds = st_malloc(stList_length(seqFrags) * sizeof(double));
    double *scoreAdjustmentsCommonEnds = st_malloc(stList_length(seqFrags) * sizeof(double));
    for(int64_t i=0; i<stList_length(seqFrags); i++) {
        SeqFrag *seqFrag = stList_get(seqFrags, i);
        End *otherEnd = flower_getEnd(end_getFlower(end), seqFrag->rightEndId);
        assert(otherEnd != NULL);
        assert(stHash_search(endInstanceNumbers, otherEnd) != NULL);
        int64_t commonInstanceNumber = *(int64_t *)stHash_search(endInstanceNumbers, otherEnd);
        int64_t nonCommonInstanceNumber = stList_length(seqFrags) - commonInstanceNumber;

        assert(commonInstanceNumber > 0 && nonCommonInstanceNumber >= 0);
        assert(pairwiseAlignmentsPerSequenceNonCommonEnds[i] <= nonCommonInstanceNumber);
        assert(pairwiseAlignmentsPerSequenceNonCommonEnds[i] >= 0);
        assert(pairwiseAlignmentsPerSequenceCommonEnds[i] < commonInstanceNumber);
        assert(pairwiseAlignmentsPerSequenceCommonEnds[i] >= 0);

        //scoreAdjustmentsNonCommonEnds[i] = ((double)nonCommonInstanceNumber + commonInstanceNumber - 1)/(pairwiseAlignmentsPerSequenceNonCommonEnds[i] + pairwiseAlignmentsPerSequenceCommonEnds[i]);
        //scoreAdjustmentsCommonEnds[i] = scoreAdjustmentsNonCommonEnds[i];
        if(pairwiseAlignmentsPerSequenceNonCommonEnds[i] > 0) {
          scoreAdjustmentsNonCommonEnds[i] = ((double)nonCommonInstanceNumber)/pairwiseAlignmentsPerSequenceNonCommonEnds[i];
          assert(scoreAdjustmentsNonCommonEnds[i] >= 1.0);
          assert(scoreAdjustmentsNonCommonEnds[i] <= nonCommonInstanceNumber);
        }
        else {
          scoreAdjustmentsNonCommonEnds[i] = INT64_MIN;
        }
        if(pairwiseAlignmentsPerSequenceCommonEnds[i] > 0) {
          scoreAdjustmentsCommonEnds[i] = ((double)commonInstanceNumber-1)/pairwiseAlignmentsPerSequenceCommonEnds[i];
          assert(scoreAdjustmentsCommonEnds[i] >= 1.0);
          assert(scoreAdjustmentsCommonEnds[i] <= commonInstanceNumber-1);
        }
        else {
          scoreAdjustmentsCommonEnds[i] = INT64_MIN;
        }
    }

    //Convert the alignment pairs to an alignment of the caps..
    stSortedSet *sortedAlignment =
                stSortedSet_construct3((int (*)(const void *, const void *))alignedPair_cmpFn,
                (void (*)(void *))alignedPair_destruct);
    while(stList_length(mA->alignedPairs) > 0) {
        stIntTuple *alignedPair = stList_pop(mA->alignedPairs);
        assert(stIntTuple_length(alignedPair) == 5);
        int64_t seqIndex1 = stIntTuple_get(alignedPair, 1);
        int64_t seqIndex2 = stIntTuple_get(alignedPair, 3);
        AdjacencySequence *i = stList_get(sequences, seqIndex1);
        AdjacencySequence *j = stList_get(sequences, seqIndex2);
        assert(i != j);
        int64_t offset1 = stIntTuple_get(alignedPair, 2);
        int64_t offset2 = stIntTuple_get(alignedPair, 4);
        int64_t score = stIntTuple_get(alignedPair, 0);
        if(score <= 0) { //Happens when indel probs are included
            score = 1; //This is the minimum
        }
        assert(score > 0 && score <= PAIR_ALIGNMENT_PROB_1);
        SeqFrag *seqFrag1 = stList_get(seqFrags, seqIndex1);
        SeqFrag *seqFrag2 = stList_get(seqFrags, seqIndex2);
        assert(seqFrag1 != seqFrag2);
        double *scoreAdjustments = seqFrag1->rightEndId == seqFrag2->rightEndId ? scoreAdjustmentsCommonEnds : scoreAdjustmentsNonCommonEnds;
        assert(scoreAdjustments[seqIndex1] != INT64_MIN);
        assert(scoreAdjustments[seqIndex2] != INT64_MIN);
        AlignedPair *alignedPair2 = alignedPair_construct(
                i->subsequenceIdentifier, i->start + (i->strand ? offset1 : -offset1), i->strand,
                j->subsequenceIdentifier, j->start + (j->strand ? offset2 : -offset2), j->strand,
                score*scoreAdjustments[seqIndex1], score*scoreAdjustments[seqIndex2]); //Do the reweighting here.
        assert(stSortedSet_search(sortedAlignment, alignedPair2) == NULL);
        assert(stSortedSet_search(sortedAlignment, alignedPair2->reverse) == NULL);
        stSortedSet_insert(sortedAlignment, alignedPair2);
        stSortedSet_insert(sortedAlignment, alignedPair2->reverse);
        stIntTuple_destruct(alignedPair);
    }
    //Cleanup
    stList_destruct(seqFrags);
    stList_destruct(sequences);
    free(pairwiseAlignmentsPerSequenceNonCommonEnds);
    free(pairwiseAlignmentsPerSequenceCommonEnds);
    free(scoreAdjustmentsNonCommonEnds);
    free(scoreAdjustmentsCommonEnds);
    multipleAlignment_destruct(mA);
    stHash_destruct(endInstanceNumbers);

    return sortedAlignment;
}

void writeEndAlignmentToDisk(End *end, stSortedSet *endAlignment, FILE *fileHandle) {
    fprintf(fileHandle, "%" PRIi64 " %" PRIi64 "\n", end_getName(end), stSortedSet_size(endAlignment));
    stSortedSetIterator *it = stSortedSet_getIterator(endAlignment);
    AlignedPair *aP;
    while((aP = stSortedSet_getNext(it)) != NULL) {
        fprintf(fileHandle, "%" PRIi64 " %" PRIi64 " %i %" PRIi64 " ", aP->subsequenceIdentifier, aP->position, aP->strand, aP->score);
        aP = aP->reverse;
        fprintf(fileHandle, "%" PRIi64 " %" PRIi64 " %i %" PRIi64 "\n", aP->subsequenceIdentifier, aP->position, aP->strand, aP->score);
    }
    stSortedSet_destructIterator(it);
}

stSortedSet *loadEndAlignmentFromDisk(Flower *flower, FILE *fileHandle, End **end) {
    stSortedSet *endAlignment =
                stSortedSet_construct3((int (*)(const void *, const void *))alignedPair_cmpFn,
                (void (*)(void *))alignedPair_destruct);
    char *line = stFile_getLineFromFile(fileHandle);
    if(line == NULL) {
        *end = NULL;
        return NULL;
    }
    Name flowerName;
    int64_t lineNumber;
    int64_t i = sscanf(line, "%" PRIi64 " %" PRIi64 "", &flowerName, &lineNumber);
    if(i != 2 || lineNumber < 0) {
        st_errAbort("We encountered a mis-specified name in loading the first line of an end alignment from the disk: '%s'\n", line);
    }
    *end = flower_getEnd(flower, flowerName);
    if(*end == NULL) {
        st_errAbort("We encountered an end name that is not in the database: '%s'\n", line);
    }
    free(line);    
    for(int64_t i=0; i<lineNumber; i++) {
        line = stFile_getLineFromFile(fileHandle);
        if(line == NULL) {
            st_errAbort("Got a null line when parsing an end alignment\n");
        }
        int64_t sI1, sI2;
        int64_t p1, st1, p2, st2, score1, score2;
        int64_t i = sscanf(line, "%" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 " %" PRIi64 "", &sI1, &p1, &st1, &score1, &sI2, &p2, &st2, &score2);
        (void)i;
        if(i != 8) {
            st_errAbort("We encountered a mis-specified name in loading an end alignment from the disk: '%s'\n", line);
        }
        stSortedSet_insert(endAlignment, alignedPair_construct(sI1, p1, st1, sI2, p2, st2, score1, score2));
        free(line);
    }
    return endAlignment;
}

typedef struct {
    int64_t  subsequenceIdentifier;
    int64_t  start;
    int64_t  rightEndId;
    uint32_t seqLen;
    uint8_t  strand;
    uint8_t  pad[3];
} RcCapWireDesc;

#define RC_BAR_RES_FLAG_RLE_V3 0x524C4533u /* "RLE3" diagonal-segment + const/var int32 score wire format */
#define RC_RLE3_LEN_MASK       0x3FFFFFFFu
#define RC_RLE3_NEG_STEP       0x40000000u
#define RC_RLE3_VAR_SCORE      0x80000000u

typedef struct {
    uint64_t taskId;
    int64_t  endName;
    uint32_t numPairs; /* Legacy v0: # of RcAlignedPairWire; RLE v3: # of RcAlignedSegWire */
    uint32_t reserved; /* 0 = legacy RcAlignedPairWire; RC_BAR_RES_FLAG_RLE_V3 = RLE v3 */
} RcEndResultWireHdr;

typedef struct {
    uint32_t numCaps;
    uint32_t numVarScores;
} RcEndResultRle3Meta;

typedef struct {
    int64_t  sI;
    int64_t  start;
    int64_t  rightEndId;
    double   adjCommon;
    double   adjNonCommon;
    uint8_t  strand;
    uint8_t  pad[7];
} RcResCapWire;

typedef struct {
    uint16_t idx1;
    uint16_t idx2;
    uint32_t off1;
    uint32_t off2;
    uint32_t lenAndFlags; /* bits 0..29 = len; bit 30 = negStep (-1); bit 31 = varScores */
    int32_t  constScore;  /* exact score (1..PAIR_ALIGNMENT_PROB_1=10000000) when varScores == 0 */
} RcAlignedSegWire;

typedef struct {
    int64_t sI1;
    int64_t p1;
    int64_t score1;
    int64_t sI2;
    int64_t p2;
    int64_t score2;
    uint8_t st1;
    uint8_t st2;
    uint8_t pad[6];
} RcAlignedPairWire;

static void rcBar_bufAppend(uint8_t **buf, size_t *len, size_t *cap, const void *src, size_t n) {
    if (n == 0) return;
    if (*len + n > *cap) {
        size_t ncap = (*cap == 0) ? 65536u : (*cap * 2u);
        while (ncap < *len + n) ncap *= 2u;
        *buf = (uint8_t *)st_realloc(*buf, ncap);
        *cap = ncap;
    }
    memcpy(*buf + *len, src, n);
    *len += n;
}

void rcBar_serializeEndTask(End *end, int64_t maxSequenceLength, uint64_t taskId,
                            uint8_t **ioBuf, size_t *ioLen, size_t *ioCap) {
    stList *sequences = stList_construct3(0, (void (*)(void *))adjacencySequence_destruct);
    stList *rightIds  = stList_construct3(0, free);

    End_InstanceIterator *it = end_getInstanceIterator(end);
    Cap *cap;
    uint32_t totalSeqBytes = 0;
    while ((cap = end_getNext(it)) != NULL) {
        if (cap_getSide(cap)) {
            cap = cap_getReverse(cap);
        }
        AdjacencySequence *adj = adjacencySequence_construct(cap, maxSequenceLength);
        stList_append(sequences, adj);
        End *otherEnd = end_getPositiveOrientation(cap_getEnd(cap_getAdjacency(cap)));
        int64_t *rid = (int64_t *)st_malloc(sizeof(int64_t));
        *rid = end_getName(otherEnd);
        stList_append(rightIds, rid);
        totalSeqBytes += (uint32_t)strlen(adj->string);
    }
    end_destructInstanceIterator(it);

    uint32_t numCaps = (uint32_t)stList_length(sequences);
    RcFlowerTaskHeader hdr;
    hdr.taskId        = taskId;
    hdr.endName       = end_getName(end);
    hdr.numCaps       = numCaps;
    hdr.totalSeqBytes = totalSeqBytes;
    rcBar_bufAppend(ioBuf, ioLen, ioCap, &hdr, sizeof(hdr));

    for (uint32_t i = 0; i < numCaps; i++) {
        AdjacencySequence *adj = stList_get(sequences, i);
        int64_t *rid = stList_get(rightIds, i);
        RcCapWireDesc cd;
        memset(&cd, 0, sizeof(cd));
        cd.subsequenceIdentifier = adj->subsequenceIdentifier;
        cd.start                 = adj->start;
        cd.rightEndId            = *rid;
        cd.seqLen                = (uint32_t)strlen(adj->string);
        cd.strand                = adj->strand ? 1u : 0u;
        rcBar_bufAppend(ioBuf, ioLen, ioCap, &cd, sizeof(cd));
        rcBar_bufAppend(ioBuf, ioLen, ioCap, adj->string, cd.seqLen);
    }

    stList_destruct(rightIds);
    stList_destruct(sequences);
}

size_t rcBar_peekSerializedTaskSize(const uint8_t *taskPtr, size_t availBytes) {
    assert(availBytes >= sizeof(RcFlowerTaskHeader));
    RcFlowerTaskHeader hdr;
    memcpy(&hdr, taskPtr, sizeof(hdr));
    return sizeof(RcFlowerTaskHeader) +
           (size_t)hdr.numCaps * sizeof(RcCapWireDesc) +
           (size_t)hdr.totalSeqBytes;
}

void rcBar_computeSerializedEndTask(StateMachine *sM,
                                    const uint8_t *taskPtr, size_t taskBytes, size_t *outConsumed,
                                    int64_t spanningTrees, bool useProgressiveMerging, float gapGamma,
                                    PairwiseAlignmentParameters *p,
                                    uint8_t **ioOutBuf, size_t *ioOutLen, size_t *ioOutCap) {
    assert(taskBytes >= sizeof(RcFlowerTaskHeader));
    RcFlowerTaskHeader hdr;
    memcpy(&hdr, taskPtr, sizeof(hdr));
    size_t pos = sizeof(hdr);

    uint32_t nCaps = hdr.numCaps;
    RcCapWireDesc *caps = (RcCapWireDesc *)st_malloc(sizeof(RcCapWireDesc) * (nCaps > 0 ? nCaps : 1));
    stList *seqFrags = stList_construct3(0, (void (*)(void *))seqFrag_destruct);

    for (uint32_t i = 0; i < nCaps; i++) {
        assert(pos + sizeof(RcCapWireDesc) <= taskBytes);
        memcpy(&caps[i], taskPtr + pos, sizeof(RcCapWireDesc));
        pos += sizeof(RcCapWireDesc);
        assert(pos + caps[i].seqLen <= taskBytes);
        char *sCopy = (char *)st_malloc((size_t)caps[i].seqLen + 1u);
        if (caps[i].seqLen > 0) memcpy(sCopy, taskPtr + pos, caps[i].seqLen);
        sCopy[caps[i].seqLen] = '\0';
        pos += caps[i].seqLen;
        stList_append(seqFrags, seqFrag_construct(sCopy, 0, caps[i].rightEndId));
        free(sCopy);
    }
    if (outConsumed) *outConsumed = pos;

    MultipleAlignment *mA = makeAlignment(sM, seqFrags, spanningTrees, 100000000,
                                          useProgressiveMerging, gapGamma, p);

    int64_t nSeqs = stList_length(seqFrags);
    int64_t *pwNonCommon = (int64_t *)st_calloc(nSeqs > 0 ? nSeqs : 1, sizeof(int64_t));
    int64_t *pwCommon    = (int64_t *)st_calloc(nSeqs > 0 ? nSeqs : 1, sizeof(int64_t));
    for (int64_t i = 0; i < stList_length(mA->chosenPairwiseAlignments); i++) {
        stIntTuple *pa = stList_get(mA->chosenPairwiseAlignments, i);
        int64_t s1 = stIntTuple_get(pa, 1);
        int64_t s2 = stIntTuple_get(pa, 2);
        SeqFrag *f1 = stList_get(seqFrags, s1);
        SeqFrag *f2 = stList_get(seqFrags, s2);
        int64_t *arr = (f1->rightEndId == f2->rightEndId) ? pwCommon : pwNonCommon;
        arr[s1]++;
        arr[s2]++;
    }

    double *adjNonCommon = (double *)st_malloc(sizeof(double) * (nSeqs > 0 ? nSeqs : 1));
    double *adjCommon    = (double *)st_malloc(sizeof(double) * (nSeqs > 0 ? nSeqs : 1));
    for (int64_t i = 0; i < nSeqs; i++) {
        SeqFrag *fi = stList_get(seqFrags, i);
        int64_t commonCnt = 0;
        for (int64_t j = 0; j < nSeqs; j++) {
            SeqFrag *fj = stList_get(seqFrags, j);
            if (fj->rightEndId == fi->rightEndId) commonCnt++;
        }
        int64_t nonCommonCnt = nSeqs - commonCnt;
        adjNonCommon[i] = (pwNonCommon[i] > 0) ? (((double)nonCommonCnt) / pwNonCommon[i]) : (double)INT64_MIN;
        adjCommon[i]    = (pwCommon[i] > 0) ? (((double)(commonCnt - 1)) / pwCommon[i]) : (double)INT64_MIN;
    }

    int64_t nPairs64 = stList_length(mA->alignedPairs);
    bool tryRle = (nPairs64 >= 4 && nCaps <= 65535u && nSeqs == (int64_t)nCaps);
    RcAlignedSegWire *segs = NULL;
    size_t nSegs = 0, segCap = 0;
    int32_t *varScores = NULL;
    size_t nVarScores = 0, varCap = 0;

    if (tryRle) {
        segCap = (size_t)(nPairs64 < 64 ? nPairs64 : 64);
        segs = (RcAlignedSegWire *)st_malloc(sizeof(RcAlignedSegWire) * segCap);
        for (int64_t pi = 0; pi < nPairs64; pi++) {
            stIntTuple *ap = stList_get(mA->alignedPairs, pi);
            int64_t idx1 = stIntTuple_get(ap, 1);
            int64_t off1 = stIntTuple_get(ap, 2);
            int64_t idx2 = stIntTuple_get(ap, 3);
            int64_t off2 = stIntTuple_get(ap, 4);
            int64_t sc   = stIntTuple_get(ap, 0);
            if (sc <= 0) sc = 1;
            if (idx1 < 0 || idx1 >= (int64_t)nCaps || idx2 < 0 || idx2 >= (int64_t)nCaps ||
                off1 < 0 || off1 > (int64_t)UINT32_MAX || off2 < 0 || off2 > (int64_t)UINT32_MAX ||
                sc > (int64_t)INT32_MAX) {
                tryRle = false;
                break;
            }
            uint16_t u1  = (uint16_t)idx1;
            uint16_t u2  = (uint16_t)idx2;
            uint32_t o1  = (uint32_t)off1;
            uint32_t o2  = (uint32_t)off2;
            int32_t  s32 = (int32_t)sc;

            bool merged = false;
            if (nSegs > 0) {
                RcAlignedSegWire *last = &segs[nSegs - 1];
                uint32_t len = last->lenAndFlags & RC_RLE3_LEN_MASK;
                if (last->idx1 == u1 && last->idx2 == u2 && len < RC_RLE3_LEN_MASK) {
                    bool diagMatch = false;
                    uint32_t stepBit = last->lenAndFlags & RC_RLE3_NEG_STEP;
                    if (len == 1u) {
                        if (o1 == last->off1 + 1u && o2 == last->off2 + 1u) {
                            diagMatch = true;
                            stepBit = 0u;
                        } else if (last->off1 >= 1u && last->off2 >= 1u &&
                                   o1 == last->off1 - 1u && o2 == last->off2 - 1u) {
                            diagMatch = true;
                            stepBit = RC_RLE3_NEG_STEP;
                        }
                    } else if (stepBit == 0u) {
                        if (o1 == last->off1 + len && o2 == last->off2 + len) diagMatch = true;
                    } else {
                        if (last->off1 >= len && last->off2 >= len &&
                            o1 == last->off1 - len && o2 == last->off2 - len) diagMatch = true;
                    }

                    if (diagMatch) {
                        uint32_t varBit = last->lenAndFlags & RC_RLE3_VAR_SCORE;
                        if (varBit == 0u) {
                            if (s32 != last->constScore) {
                                size_t need = nVarScores + (size_t)len + 1u;
                                if (need > varCap) {
                                    size_t nc = (varCap == 0u) ? 256u : varCap;
                                    while (nc < need) nc *= 2u;
                                    varScores = (int32_t *)st_realloc(varScores, sizeof(int32_t) * nc);
                                    varCap = nc;
                                }
                                for (uint32_t t = 0; t < len; t++) varScores[nVarScores++] = last->constScore;
                                varScores[nVarScores++] = s32;
                                varBit = RC_RLE3_VAR_SCORE;
                            }
                        } else {
                            if (nVarScores + 1u > varCap) {
                                size_t nc = (varCap == 0u) ? 256u : (varCap * 2u);
                                varScores = (int32_t *)st_realloc(varScores, sizeof(int32_t) * nc);
                                varCap = nc;
                            }
                            varScores[nVarScores++] = s32;
                        }
                        last->lenAndFlags = (len + 1u) | stepBit | varBit;
                        merged = true;
                    }
                }
            }
            if (!merged) {
                if (nSegs == segCap) {
                    segCap *= 2u;
                    segs = (RcAlignedSegWire *)st_realloc(segs, sizeof(RcAlignedSegWire) * segCap);
                }
                segs[nSegs].idx1        = u1;
                segs[nSegs].idx2        = u2;
                segs[nSegs].off1        = o1;
                segs[nSegs].off2        = o2;
                segs[nSegs].lenAndFlags = 1u;
                segs[nSegs].constScore  = s32;
                nSegs++;
            }
        }
    }

    size_t legacyBytes = sizeof(RcEndResultWireHdr) + (size_t)nPairs64 * sizeof(RcAlignedPairWire);
    size_t rleBytes    = sizeof(RcEndResultWireHdr) + sizeof(RcEndResultRle3Meta) +
                         (size_t)nCaps * sizeof(RcResCapWire) +
                         nSegs * sizeof(RcAlignedSegWire) +
                         nVarScores * sizeof(int32_t);

    if (tryRle && rleBytes < legacyBytes &&
        nSegs <= (size_t)UINT32_MAX && nVarScores <= (size_t)UINT32_MAX) {
        RcEndResultWireHdr rhdr;
        rhdr.taskId   = hdr.taskId;
        rhdr.endName  = hdr.endName;
        rhdr.numPairs = (uint32_t)nSegs;
        rhdr.reserved = RC_BAR_RES_FLAG_RLE_V3;
        rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &rhdr, sizeof(rhdr));

        RcEndResultRle3Meta meta;
        meta.numCaps      = nCaps;
        meta.numVarScores = (uint32_t)nVarScores;
        rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &meta, sizeof(meta));

        for (uint32_t i = 0; i < nCaps; i++) {
            RcResCapWire cw;
            memset(&cw, 0, sizeof(cw));
            cw.sI           = caps[i].subsequenceIdentifier;
            cw.start        = caps[i].start;
            cw.rightEndId   = caps[i].rightEndId;
            cw.adjCommon    = adjCommon[i];
            cw.adjNonCommon = adjNonCommon[i];
            cw.strand       = caps[i].strand;
            rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &cw, sizeof(cw));
        }
        if (nSegs > 0) {
            rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, segs, nSegs * sizeof(RcAlignedSegWire));
        }
        if (nVarScores > 0) {
            rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, varScores, nVarScores * sizeof(int32_t));
        }
    } else {
        uint32_t nPairs = (uint32_t)nPairs64;
        RcEndResultWireHdr rhdr;
        rhdr.taskId   = hdr.taskId;
        rhdr.endName  = hdr.endName;
        rhdr.numPairs = nPairs;
        rhdr.reserved = 0;
        rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &rhdr, sizeof(rhdr));

        while (stList_length(mA->alignedPairs) > 0) {
            stIntTuple *ap = stList_pop(mA->alignedPairs);
            int64_t idx1 = stIntTuple_get(ap, 1);
            int64_t off1 = stIntTuple_get(ap, 2);
            int64_t idx2 = stIntTuple_get(ap, 3);
            int64_t off2 = stIntTuple_get(ap, 4);
            int64_t sc   = stIntTuple_get(ap, 0);
            if (sc <= 0) sc = 1;
            SeqFrag *f1 = stList_get(seqFrags, idx1);
            SeqFrag *f2 = stList_get(seqFrags, idx2);
            double *sa = (f1->rightEndId == f2->rightEndId) ? adjCommon : adjNonCommon;

            RcAlignedPairWire pw;
            memset(&pw, 0, sizeof(pw));
            pw.sI1    = caps[idx1].subsequenceIdentifier;
            pw.p1     = caps[idx1].start + (caps[idx1].strand ? off1 : -off1);
            pw.st1    = caps[idx1].strand;
            pw.score1 = (int64_t)(sc * sa[idx1]);
            pw.sI2    = caps[idx2].subsequenceIdentifier;
            pw.p2     = caps[idx2].start + (caps[idx2].strand ? off2 : -off2);
            pw.st2    = caps[idx2].strand;
            pw.score2 = (int64_t)(sc * sa[idx2]);
            rcBar_bufAppend(ioOutBuf, ioOutLen, ioOutCap, &pw, sizeof(pw));
            stIntTuple_destruct(ap);
        }
    }

    free(varScores);
    free(segs);
    stList_destruct(seqFrags);
    free(caps);
    free(pwNonCommon);
    free(pwCommon);
    free(adjNonCommon);
    free(adjCommon);
    multipleAlignment_destruct(mA);
}

size_t rcBar_peekSerializedResultSize(const uint8_t *resPtr, size_t availBytes) {
    assert(availBytes >= sizeof(RcEndResultWireHdr));
    RcEndResultWireHdr rhdr;
    memcpy(&rhdr, resPtr, sizeof(rhdr));
    if (rhdr.reserved == RC_BAR_RES_FLAG_RLE_V3) {
        assert(availBytes >= sizeof(RcEndResultWireHdr) + sizeof(RcEndResultRle3Meta));
        RcEndResultRle3Meta meta;
        memcpy(&meta, resPtr + sizeof(RcEndResultWireHdr), sizeof(meta));
        return sizeof(RcEndResultWireHdr) + sizeof(RcEndResultRle3Meta) +
               (size_t)meta.numCaps * sizeof(RcResCapWire) +
               (size_t)rhdr.numPairs * sizeof(RcAlignedSegWire) +
               (size_t)meta.numVarScores * sizeof(int32_t);
    }
    return sizeof(RcEndResultWireHdr) + (size_t)rhdr.numPairs * sizeof(RcAlignedPairWire);
}

stSortedSet *rcBar_deserializeEndResult(const uint8_t *resPtr, size_t resAvail,
                                        uint64_t *outTaskId, size_t *outConsumed) {
    assert(resAvail >= sizeof(RcEndResultWireHdr));
    RcEndResultWireHdr rhdr;
    memcpy(&rhdr, resPtr, sizeof(rhdr));
    if (outTaskId) *outTaskId = rhdr.taskId;
    size_t pos = sizeof(rhdr);

    stSortedSet *sortedAlignment = stSortedSet_construct3(
        (int (*)(const void *, const void *))alignedPair_cmpFn,
        (void (*)(void *))alignedPair_destruct);

    if (rhdr.reserved == RC_BAR_RES_FLAG_RLE_V3) {
        assert(pos + sizeof(RcEndResultRle3Meta) <= resAvail);
        RcEndResultRle3Meta meta;
        memcpy(&meta, resPtr + pos, sizeof(meta));
        pos += sizeof(meta);
        size_t capBytes = (size_t)meta.numCaps * sizeof(RcResCapWire);
        size_t segBytes = (size_t)rhdr.numPairs * sizeof(RcAlignedSegWire);
        size_t varBytes = (size_t)meta.numVarScores * sizeof(int32_t);
        assert(pos + capBytes + segBytes + varBytes <= resAvail);

        const uint8_t *rcapsPtr = resPtr + pos; pos += capBytes;
        const uint8_t *segsPtr  = resPtr + pos; pos += segBytes;
        const uint8_t *varsPtr  = resPtr + pos; pos += varBytes;
        size_t varIdx = 0;

        for (uint32_t i = 0; i < rhdr.numPairs; i++) {
            RcAlignedSegWire sw;
            memcpy(&sw, segsPtr + (size_t)i * sizeof(sw), sizeof(sw));
            RcResCapWire c1, c2;
            memcpy(&c1, rcapsPtr + (size_t)sw.idx1 * sizeof(c1), sizeof(c1));
            memcpy(&c2, rcapsPtr + (size_t)sw.idx2 * sizeof(c2), sizeof(c2));
            const bool isCommon  = (c1.rightEndId == c2.rightEndId);
            const double adj1    = isCommon ? c1.adjCommon : c1.adjNonCommon;
            const double adj2    = isCommon ? c2.adjCommon : c2.adjNonCommon;
            const uint32_t slen  = sw.lenAndFlags & RC_RLE3_LEN_MASK;
            const int64_t step   = (sw.lenAndFlags & RC_RLE3_NEG_STEP) ? -1 : 1;
            const bool hasVar    = (sw.lenAndFlags & RC_RLE3_VAR_SCORE) != 0u;
            const int64_t dp1    = c1.strand ? step : -step;
            const int64_t dp2    = c2.strand ? step : -step;
            int64_t p1 = c1.start + (c1.strand ? (int64_t)sw.off1 : -(int64_t)sw.off1);
            int64_t p2 = c2.start + (c2.strand ? (int64_t)sw.off2 : -(int64_t)sw.off2);

            if (!hasVar) {
                const int64_t score1 = (int64_t)((int64_t)sw.constScore * adj1);
                const int64_t score2 = (int64_t)((int64_t)sw.constScore * adj2);
                for (uint32_t t = 0; t < slen; t++) {
                    AlignedPair *ap = alignedPair_construct(
                        c1.sI, p1, c1.strand != 0,
                        c2.sI, p2, c2.strand != 0,
                        score1, score2);
                    stSortedSet_insert(sortedAlignment, ap);
                    stSortedSet_insert(sortedAlignment, ap->reverse);
                    p1 += dp1;
                    p2 += dp2;
                }
            } else {
                for (uint32_t t = 0; t < slen; t++) {
                    int32_t sc32 = 1;
                    memcpy(&sc32, varsPtr + (varIdx++) * sizeof(int32_t), sizeof(int32_t));
                    const int64_t score1 = (int64_t)((int64_t)sc32 * adj1);
                    const int64_t score2 = (int64_t)((int64_t)sc32 * adj2);
                    AlignedPair *ap = alignedPair_construct(
                        c1.sI, p1, c1.strand != 0,
                        c2.sI, p2, c2.strand != 0,
                        score1, score2);
                    stSortedSet_insert(sortedAlignment, ap);
                    stSortedSet_insert(sortedAlignment, ap->reverse);
                    p1 += dp1;
                    p2 += dp2;
                }
            }
        }
        assert(varIdx == (size_t)meta.numVarScores);
        if (outConsumed) *outConsumed = pos;
        return sortedAlignment;
    }

    assert(pos + (size_t)rhdr.numPairs * sizeof(RcAlignedPairWire) <= resAvail);
    for (uint32_t i = 0; i < rhdr.numPairs; i++) {
        RcAlignedPairWire pw;
        memcpy(&pw, resPtr + pos, sizeof(pw));
        pos += sizeof(pw);
        AlignedPair *ap = alignedPair_construct(
            pw.sI1, pw.p1, pw.st1 != 0,
            pw.sI2, pw.p2, pw.st2 != 0,
            pw.score1, pw.score2);
        stSortedSet_insert(sortedAlignment, ap);
        stSortedSet_insert(sortedAlignment, ap->reverse);
    }
    if (outConsumed) *outConsumed = pos;
    return sortedAlignment;
}

/* ============================================================================
 * Phase 2: Flat Contiguous Sorted End Alignment (Zero RB-Tree, Zero per-pair malloc)
 * ============================================================================ */

static inline bool rcFlatPair_less(const RcFlatPair *a, const RcFlatPair *b) {
    if (a->sI1 != b->sI1) return a->sI1 < b->sI1;
    if (a->p1  != b->p1)  return a->p1  < b->p1;
    if (a->st1 != b->st1) return a->st1 < b->st1;
    if (a->sI2 != b->sI2) return a->sI2 < b->sI2;
    if (a->p2  != b->p2)  return a->p2  < b->p2;
    return a->st2 < b->st2;
}

static void rcFlatPair_insertionSort(RcFlatPair *arr, size_t n) {
    for (size_t i = 1; i < n; i++) {
        RcFlatPair key = arr[i];
        size_t j = i;
        while (j > 0 && rcFlatPair_less(&key, &arr[j - 1])) {
            arr[j] = arr[j - 1];
            j--;
        }
        arr[j] = key;
    }
}

static void rcFlatPair_siftDown(RcFlatPair *arr, size_t start, size_t n) {
    size_t root = start;
    for (;;) {
        size_t child = root * 2u + 1u;
        if (child >= n) break;
        if (child + 1u < n && rcFlatPair_less(&arr[child], &arr[child + 1u])) {
            child++;
        }
        if (rcFlatPair_less(&arr[root], &arr[child])) {
            RcFlatPair tmp = arr[root];
            arr[root] = arr[child];
            arr[child] = tmp;
            root = child;
        } else {
            break;
        }
    }
}

static void rcFlatPair_heapSort(RcFlatPair *arr, size_t n) {
    if (n < 2u) return;
    for (size_t i = n / 2u; i-- > 0;) {
        rcFlatPair_siftDown(arr, i, n);
    }
    for (size_t end = n - 1u; end > 0; end--) {
        RcFlatPair tmp = arr[0];
        arr[0] = arr[end];
        arr[end] = tmp;
        rcFlatPair_siftDown(arr, 0, end);
    }
}

static void rcFlatPair_introSort(RcFlatPair *arr, size_t n, int depthLimit) {
    while (n > 24u) {
        if (depthLimit <= 0) {
            rcFlatPair_heapSort(arr, n);
            return;
        }
        depthLimit--;
        size_t mid = n >> 1;
        /* Median-of-three pivot */
        if (rcFlatPair_less(&arr[mid], &arr[0])) {
            RcFlatPair t = arr[0]; arr[0] = arr[mid]; arr[mid] = t;
        }
        if (rcFlatPair_less(&arr[n - 1u], &arr[0])) {
            RcFlatPair t = arr[0]; arr[0] = arr[n - 1u]; arr[n - 1u] = t;
        }
        if (rcFlatPair_less(&arr[n - 1u], &arr[mid])) {
            RcFlatPair t = arr[mid]; arr[mid] = arr[n - 1u]; arr[n - 1u] = t;
        }
        RcFlatPair pivot = arr[mid];
        size_t i = 0, j = n - 1u;
        for (;;) {
            while (rcFlatPair_less(&arr[i], &pivot)) i++;
            while (rcFlatPair_less(&pivot, &arr[j])) j--;
            if (i >= j) break;
            RcFlatPair t = arr[i]; arr[i] = arr[j]; arr[j] = t;
            i++;
            j--;
        }
        size_t leftN = j + 1u;
        size_t rightN = n - leftN;
        if (leftN < rightN) {
            rcFlatPair_introSort(arr, leftN, depthLimit);
            arr += leftN;
            n = rightN;
        } else {
            rcFlatPair_introSort(arr + leftN, rightN, depthLimit);
            n = leftN;
        }
    }
    if (n > 1u) {
        rcFlatPair_insertionSort(arr, n);
    }
}

void rcFlatPair_sort(RcFlatPair *arr, size_t n) {
    if (n < 2u) return;
    int depthLimit = 0;
    for (size_t m = n; m > 1u; m >>= 1) depthLimit += 2;
    rcFlatPair_introSort(arr, n, depthLimit);
}

void rcFlatEndAln_destruct(RcFlatEndAln *aln) {
    if (aln == NULL) return;
    free(aln->pairs);
    free(aln->deleted);
    free(aln);
}

RcFlatEndAln *makeEndAlignmentFlat(StateMachine *sM, End *end, int64_t spanningTrees, int64_t maxSequenceLength,
                                   bool useProgressiveMerging, float gapGamma,
                                   PairwiseAlignmentParameters *pairwiseAlignmentBandingParameters) {
    Cap *cap;
    End_InstanceIterator *it = end_getInstanceIterator(end);
    stList *sequences = stList_construct3(0, (void (*)(void *))adjacencySequence_destruct);
    stList *seqFrags = stList_construct3(0, (void (*)(void *))seqFrag_destruct);
    stHash *endInstanceNumbers = stHash_construct2(NULL, free);
    while ((cap = end_getNext(it)) != NULL) {
        if (cap_getSide(cap)) {
            cap = cap_getReverse(cap);
        }
        AdjacencySequence *adjacencySequence = adjacencySequence_construct(cap, maxSequenceLength);
        stList_append(sequences, adjacencySequence);
        assert(cap_getAdjacency(cap) != NULL);
        End *otherEnd = end_getPositiveOrientation(cap_getEnd(cap_getAdjacency(cap)));
        stList_append(seqFrags, seqFrag_construct(adjacencySequence->string, 0, end_getName(otherEnd)));
        int64_t *c = stHash_search(endInstanceNumbers, otherEnd);
        if (c == NULL) {
            c = st_calloc(1, sizeof(int64_t));
            stHash_insert(endInstanceNumbers, otherEnd, c);
        }
        (*c)++;
    }
    end_destructInstanceIterator(it);

    MultipleAlignment *mA = makeAlignment(sM, seqFrags, spanningTrees, 100000000,
                                          useProgressiveMerging, gapGamma, pairwiseAlignmentBandingParameters);

    int64_t nPairs64 = stList_length(mA->alignedPairs);
    RcFlatEndAln *out = NULL;
    if (nPairs64 > 0) {
        int64_t nSeqs = stList_length(seqFrags);
        int64_t *pairwiseAlignmentsPerSequenceNonCommonEnds = st_calloc((size_t)nSeqs, sizeof(int64_t));
        int64_t *pairwiseAlignmentsPerSequenceCommonEnds = st_calloc((size_t)nSeqs, sizeof(int64_t));
        for (int64_t i = 0; i < stList_length(mA->chosenPairwiseAlignments); i++) {
            stIntTuple *pairwiseAlignment = stList_get(mA->chosenPairwiseAlignments, i);
            int64_t seq1 = stIntTuple_get(pairwiseAlignment, 1);
            int64_t seq2 = stIntTuple_get(pairwiseAlignment, 2);
            SeqFrag *seqFrag1 = stList_get(seqFrags, seq1);
            SeqFrag *seqFrag2 = stList_get(seqFrags, seq2);
            int64_t *arr = (seqFrag1->rightEndId == seqFrag2->rightEndId)
                               ? pairwiseAlignmentsPerSequenceCommonEnds
                               : pairwiseAlignmentsPerSequenceNonCommonEnds;
            arr[seq1]++;
            arr[seq2]++;
        }

        double *scoreAdjustmentsNonCommonEnds = st_malloc((size_t)nSeqs * sizeof(double));
        double *scoreAdjustmentsCommonEnds = st_malloc((size_t)nSeqs * sizeof(double));
        for (int64_t i = 0; i < nSeqs; i++) {
            SeqFrag *seqFrag = stList_get(seqFrags, i);
            End *otherEnd = flower_getEnd(end_getFlower(end), seqFrag->rightEndId);
            int64_t commonInstanceNumber = *(int64_t *)stHash_search(endInstanceNumbers, otherEnd);
            int64_t nonCommonInstanceNumber = nSeqs - commonInstanceNumber;
            if (pairwiseAlignmentsPerSequenceNonCommonEnds[i] > 0) {
                scoreAdjustmentsNonCommonEnds[i] = ((double)nonCommonInstanceNumber) / pairwiseAlignmentsPerSequenceNonCommonEnds[i];
            } else {
                scoreAdjustmentsNonCommonEnds[i] = (double)INT64_MIN;
            }
            if (pairwiseAlignmentsPerSequenceCommonEnds[i] > 0) {
                scoreAdjustmentsCommonEnds[i] = ((double)(commonInstanceNumber - 1)) / pairwiseAlignmentsPerSequenceCommonEnds[i];
            } else {
                scoreAdjustmentsCommonEnds[i] = (double)INT64_MIN;
            }
        }

        size_t nPairs = (size_t)nPairs64;
        out = (RcFlatEndAln *)st_malloc(sizeof(RcFlatEndAln));
        out->pairs    = (RcFlatPair *)st_malloc(2u * nPairs * sizeof(RcFlatPair));
        out->deleted  = NULL;
        out->len      = 2u * nPairs;
        out->numPairs = nPairs;

        size_t w = 0;
        for (int64_t pi = 0; pi < nPairs64; pi++) {
            stIntTuple *ap = stList_get(mA->alignedPairs, pi);
            int64_t seqIndex1 = stIntTuple_get(ap, 1);
            int64_t seqIndex2 = stIntTuple_get(ap, 3);
            AdjacencySequence *s1 = stList_get(sequences, seqIndex1);
            AdjacencySequence *s2 = stList_get(sequences, seqIndex2);
            int64_t offset1 = stIntTuple_get(ap, 2);
            int64_t offset2 = stIntTuple_get(ap, 4);
            int64_t score = stIntTuple_get(ap, 0);
            if (score <= 0) score = 1;
            SeqFrag *sf1 = stList_get(seqFrags, seqIndex1);
            SeqFrag *sf2 = stList_get(seqFrags, seqIndex2);
            double *sa = (sf1->rightEndId == sf2->rightEndId)
                             ? scoreAdjustmentsCommonEnds
                             : scoreAdjustmentsNonCommonEnds;
            int64_t p1 = s1->start + (s1->strand ? offset1 : -offset1);
            int64_t p2 = s2->start + (s2->strand ? offset2 : -offset2);
            int64_t sc1 = (int64_t)(score * sa[seqIndex1]);
            int64_t sc2 = (int64_t)(score * sa[seqIndex2]);
            uint8_t st1 = s1->strand ? 1u : 0u;
            uint8_t st2 = s2->strand ? 1u : 0u;
            uint32_t pid = (uint32_t)pi;

            RcFlatPair *f = &out->pairs[w++];
            f->sI1 = s1->subsequenceIdentifier; f->p1 = p1; f->st1 = st1;
            f->sI2 = s2->subsequenceIdentifier; f->p2 = p2; f->st2 = st2;
            f->score = sc1; f->pairId = pid; f->pad[0] = 0; f->pad[1] = 0;

            RcFlatPair *r = &out->pairs[w++];
            r->sI1 = s2->subsequenceIdentifier; r->p1 = p2; r->st1 = st2;
            r->sI2 = s1->subsequenceIdentifier; r->p2 = p1; r->st2 = st1;
            r->score = sc2; r->pairId = pid; r->pad[0] = 0; r->pad[1] = 0;
        }
        rcFlatPair_sort(out->pairs, out->len);

        free(pairwiseAlignmentsPerSequenceNonCommonEnds);
        free(pairwiseAlignmentsPerSequenceCommonEnds);
        free(scoreAdjustmentsNonCommonEnds);
        free(scoreAdjustmentsCommonEnds);
    }

    stList_destruct(seqFrags);
    stList_destruct(sequences);
    multipleAlignment_destruct(mA);
    stHash_destruct(endInstanceNumbers);
    return out;
}

RcFlatEndAln *rcBar_deserializeEndResultFlat(const uint8_t *resPtr, size_t resAvail,
                                             uint64_t *outTaskId, size_t *outConsumed) {
    assert(resAvail >= sizeof(RcEndResultWireHdr));
    RcEndResultWireHdr rhdr;
    memcpy(&rhdr, resPtr, sizeof(rhdr));
    if (outTaskId) *outTaskId = rhdr.taskId;
    size_t pos = sizeof(rhdr);

    if (rhdr.reserved == RC_BAR_RES_FLAG_RLE_V3) {
        assert(pos + sizeof(RcEndResultRle3Meta) <= resAvail);
        RcEndResultRle3Meta meta;
        memcpy(&meta, resPtr + pos, sizeof(meta));
        pos += sizeof(meta);
        size_t capBytes = (size_t)meta.numCaps * sizeof(RcResCapWire);
        size_t segBytes = (size_t)rhdr.numPairs * sizeof(RcAlignedSegWire);
        size_t varBytes = (size_t)meta.numVarScores * sizeof(int32_t);
        assert(pos + capBytes + segBytes + varBytes <= resAvail);

        const uint8_t *rcapsPtr = resPtr + pos; pos += capBytes;
        const uint8_t *segsPtr  = resPtr + pos; pos += segBytes;
        const uint8_t *varsPtr  = resPtr + pos; pos += varBytes;

        /* Pre-count total unordered pairs for a single flat allocation */
        size_t totalPairs = 0;
        for (uint32_t i = 0; i < rhdr.numPairs; i++) {
            RcAlignedSegWire sw;
            memcpy(&sw, segsPtr + (size_t)i * sizeof(sw), sizeof(sw));
            totalPairs += (size_t)(sw.lenAndFlags & RC_RLE3_LEN_MASK);
        }
        if (outConsumed) *outConsumed = pos;
        if (totalPairs == 0) return NULL;

        RcFlatEndAln *out = (RcFlatEndAln *)st_malloc(sizeof(RcFlatEndAln));
        out->pairs    = (RcFlatPair *)st_malloc(2u * totalPairs * sizeof(RcFlatPair));
        out->deleted  = NULL;
        out->len      = 2u * totalPairs;
        out->numPairs = totalPairs;

        size_t varIdx = 0;
        size_t w = 0;
        uint32_t pid = 0;
        for (uint32_t i = 0; i < rhdr.numPairs; i++) {
            RcAlignedSegWire sw;
            memcpy(&sw, segsPtr + (size_t)i * sizeof(sw), sizeof(sw));
            RcResCapWire c1, c2;
            memcpy(&c1, rcapsPtr + (size_t)sw.idx1 * sizeof(c1), sizeof(c1));
            memcpy(&c2, rcapsPtr + (size_t)sw.idx2 * sizeof(c2), sizeof(c2));
            const bool isCommon  = (c1.rightEndId == c2.rightEndId);
            const double adj1    = isCommon ? c1.adjCommon : c1.adjNonCommon;
            const double adj2    = isCommon ? c2.adjCommon : c2.adjNonCommon;
            const uint32_t slen  = sw.lenAndFlags & RC_RLE3_LEN_MASK;
            const int64_t step   = (sw.lenAndFlags & RC_RLE3_NEG_STEP) ? -1 : 1;
            const bool hasVar    = (sw.lenAndFlags & RC_RLE3_VAR_SCORE) != 0u;
            const uint8_t st1    = c1.strand ? 1u : 0u;
            const uint8_t st2    = c2.strand ? 1u : 0u;
            const int64_t dp1    = st1 ? step : -step;
            const int64_t dp2    = st2 ? step : -step;
            int64_t p1 = c1.start + (st1 ? (int64_t)sw.off1 : -(int64_t)sw.off1);
            int64_t p2 = c2.start + (st2 ? (int64_t)sw.off2 : -(int64_t)sw.off2);

            if (!hasVar) {
                const int64_t score1 = (int64_t)((int64_t)sw.constScore * adj1);
                const int64_t score2 = (int64_t)((int64_t)sw.constScore * adj2);
                for (uint32_t t = 0; t < slen; t++) {
                    RcFlatPair *f = &out->pairs[w++];
                    f->sI1 = c1.sI; f->p1 = p1; f->st1 = st1;
                    f->sI2 = c2.sI; f->p2 = p2; f->st2 = st2;
                    f->score = score1; f->pairId = pid; f->pad[0] = 0; f->pad[1] = 0;

                    RcFlatPair *r = &out->pairs[w++];
                    r->sI1 = c2.sI; r->p1 = p2; r->st1 = st2;
                    r->sI2 = c1.sI; r->p2 = p1; r->st2 = st1;
                    r->score = score2; r->pairId = pid; r->pad[0] = 0; r->pad[1] = 0;

                    pid++;
                    p1 += dp1;
                    p2 += dp2;
                }
            } else {
                for (uint32_t t = 0; t < slen; t++) {
                    int32_t sc32 = 1;
                    memcpy(&sc32, varsPtr + (varIdx++) * sizeof(int32_t), sizeof(int32_t));
                    const int64_t score1 = (int64_t)((int64_t)sc32 * adj1);
                    const int64_t score2 = (int64_t)((int64_t)sc32 * adj2);

                    RcFlatPair *f = &out->pairs[w++];
                    f->sI1 = c1.sI; f->p1 = p1; f->st1 = st1;
                    f->sI2 = c2.sI; f->p2 = p2; f->st2 = st2;
                    f->score = score1; f->pairId = pid; f->pad[0] = 0; f->pad[1] = 0;

                    RcFlatPair *r = &out->pairs[w++];
                    r->sI1 = c2.sI; r->p1 = p2; r->st1 = st2;
                    r->sI2 = c1.sI; r->p2 = p1; r->st2 = st1;
                    r->score = score2; r->pairId = pid; r->pad[0] = 0; r->pad[1] = 0;

                    pid++;
                    p1 += dp1;
                    p2 += dp2;
                }
            }
        }
        assert(varIdx == (size_t)meta.numVarScores);
        assert(w == out->len);
        rcFlatPair_sort(out->pairs, out->len);
        return out;
    }

    assert(pos + (size_t)rhdr.numPairs * sizeof(RcAlignedPairWire) <= resAvail);
    size_t nPairs = (size_t)rhdr.numPairs;
    if (nPairs == 0) {
        if (outConsumed) *outConsumed = pos;
        return NULL;
    }
    RcFlatEndAln *out = (RcFlatEndAln *)st_malloc(sizeof(RcFlatEndAln));
    out->pairs    = (RcFlatPair *)st_malloc(2u * nPairs * sizeof(RcFlatPair));
    out->deleted  = NULL;
    out->len      = 2u * nPairs;
    out->numPairs = nPairs;
    size_t w = 0;
    for (uint32_t i = 0; i < rhdr.numPairs; i++) {
        RcAlignedPairWire pw;
        memcpy(&pw, resPtr + pos, sizeof(pw));
        pos += sizeof(pw);
        uint8_t st1 = pw.st1 ? 1u : 0u;
        uint8_t st2 = pw.st2 ? 1u : 0u;

        RcFlatPair *f = &out->pairs[w++];
        f->sI1 = pw.sI1; f->p1 = pw.p1; f->st1 = st1;
        f->sI2 = pw.sI2; f->p2 = pw.p2; f->st2 = st2;
        f->score = pw.score1; f->pairId = i; f->pad[0] = 0; f->pad[1] = 0;

        RcFlatPair *r = &out->pairs[w++];
        r->sI1 = pw.sI2; r->p1 = pw.p2; r->st1 = st2;
        r->sI2 = pw.sI1; r->p2 = pw.p1; r->st2 = st1;
        r->score = pw.score2; r->pairId = i; r->pad[0] = 0; r->pad[1] = 0;
    }
    if (outConsumed) *outConsumed = pos;
    rcFlatPair_sort(out->pairs, out->len);
    return out;
}

