# SYNAPS Demo Test Cases

Selected 10 representative proteins from Helen validation TSV. These cases cover strong evidence, weak evidence, ML-only candidates, non-enzyme functions, and multi-candidate ambiguity.

## 1. NP_215039.1_532
- Category: Strong homology + structure, multiple phosphatase ECs
- Why selected: Shows strong evidence can still require choosing between several EC candidates.
- Tools: blast,foldseek,deepgose,proteinfer,protrek
- Full EC candidates: 3.1.3.11,3.1.3.2,3.1.3.70,3.1.3.85,3.9.1.3
- Partial EC candidates: 3.1.3.-
- Evidence snapshot: BLAST 100.0% id, qcov 100, bits 409.0; BLAST 100.0% id, qcov 100, bits 409.0; BLAST 100.0% id, qcov 100, bits 409.0

## 2. YP_177755.1_794
- Category: Specific full EC with strong homology
- Why selected: Good positive case for a concrete enzyme recommendation.
- Tools: blast,foldseek,deepgose,proteinfer,protrek
- Full EC candidates: 6.3.5.3
- Partial EC candidates: none
- Evidence snapshot: BLAST 84.81% id, qcov 100, bits 137.0; BLAST 84.81% id, qcov 100, bits 137.0; BLAST 84.81% id, qcov 100, bits 137.0

## 3. NP_215161.1_654
- Category: Strong evidence but partial EC only
- Why selected: Tests that the verifier does not over-upgrade partial kinase-like evidence.
- Tools: blast,foldseek,deepgose,proteinfer,protrek
- Full EC candidates: none
- Partial EC candidates: 2.7.1.-
- Evidence snapshot: BLAST 100.0% id, qcov 100, bits 993.0; BLAST 100.0% id, qcov 100, bits 993.0; BLAST 100.0% id, qcov 100, bits 993.0

## 4. NP_215326.1_816
- Category: ML/PLM-only full EC candidate
- Why selected: Tests candidate proposal logic when no BLAST/Foldseek support is present.
- Tools: deepgose,proteinfer,protrek
- Full EC candidates: 2.1.2.10
- Partial EC candidates: 2.-.-.-,2.6.1.-
- Evidence snapshot: deepgose prob 0.819; deepgose prob 0.511; deepgose prob 0.608

## 5. NP_215627.2_1107
- Category: ESD case with ML-supported enzyme candidate
- Why selected: Useful for essentiality plus uncertain candidate enzyme evidence.
- Tools: deepgose,proteinfer,protrek
- Full EC candidates: 2.3.1.275
- Partial EC candidates: none
- Evidence snapshot: deepgose prob 0.885; deepgose prob 0.75; proteinfer prob 1.0

## 6. NP_216663.1_2136
- Category: Non-enzyme biological function
- Why selected: Tests that the workflow can avoid forcing an EC for SepF/cell division function.
- Tools: blast,deepgose,proteinfer,protrek
- Full EC candidates: none
- Partial EC candidates: none
- Evidence snapshot: BLAST 100.0% id, qcov 90, bits 432.0; BLAST 100.0% id, qcov 90, bits 432.0; BLAST 100.0% id, qcov 90, bits 432.0

## 7. NP_217192.1_2666
- Category: CLEAN + oxidoreductase/metallocofactor case
- Why selected: Only CLEAN-containing case; good for multi-tool enzyme support.
- Tools: blast,foldseek,clean,deepgose,protrek
- Full EC candidates: 1.3.98.5
- Partial EC candidates: 1.-.-.-,1.11.1.-,1.3.3.-
- Evidence snapshot: BLAST 100.0% id, qcov 100, bits 473.0; BLAST 100.0% id, qcov 100, bits 473.0; BLAST 100.0% id, qcov 100, bits 473.0

## 8. NP_217547.1_3021
- Category: Multi-candidate enzyme ambiguity
- Why selected: Tests conflict handling among branching enzyme / hydrolase-like EC candidates.
- Tools: blast,foldseek,deepgose,proteinfer,protrek
- Full EC candidates: 2.4.1.18,3.3.2.10,3.3.2.11
- Partial EC candidates: 3.2.1.-
- Evidence snapshot: BLAST 100.0% id, qcov 100, bits 1059.0; BLAST 100.0% id, qcov 100, bits 1059.0; BLAST 100.0% id, qcov 100, bits 1059.0

## 9. NP_218239.2_3706
- Category: Strong Foldseek + moderate BLAST, close EC candidates
- Why selected: Good structure-supported case with two transaminase-like full ECs.
- Tools: blast,foldseek,deepgose,proteinfer,protrek
- Full EC candidates: 2.6.1.1,2.6.1.2
- Partial EC candidates: 2.-.-.-
- Evidence snapshot: BLAST 74.038% id, qcov 95, bits 635.0; Foldseek qTM 0.9923, tTM 0.9923, bits 3458; Foldseek qTM 0.9923, tTM 0.9923, bits 3458

## 10. NP_214944.1_435
- Category: DeepGO-only low evidence
- Why selected: Negative/low-information case for REVIEW and next-action behavior.
- Tools: deepgose
- Full EC candidates: none
- Partial EC candidates: none
- Evidence snapshot: deepgose prob 0.507; deepgose prob 0.787; deepgose prob 0.521

