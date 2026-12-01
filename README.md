
# 💊 Drug Screener - Drug Discovery with Python & RDKit

A Python tool that checks if a molecule can become a drug.

## What it does
It tests any molecule using 6 important drug rules:
1. Molecular Weight < 500
2. LogP < 5
3. H-Bond Donors < 5
4. H-Bond Acceptors < 10
5. TPSA < 140
6. Rotatable Bonds < 10

If a molecule has 1 or less violations, it is **DRUG-LIKE**.

## Tools Used
- Python
- RDKit
- Google Colab
- GitHub

## Tested Molecules
| Drug | Result |
| --- | --- |
| Ethanol | ✅ Drug-Like (0 Violations) |
| Aspirin | ✅ Drug-Like (0 Violations) |
| Paracetamol | ✅ Drug-Like (0 Violations) |
| Caffeine | ✅ Drug-Like (0 Violations) |

## Found Drugs That FAIL!
| Drug | Result |
| --- | --- |
| Cyclosporine | ❌ NOT Drug-Like (3 Violations) - Too Big, Must be Injection |
| Paclitaxel | ❌ NOT Drug-Like (4 Violations) - Too Big, Given by IV for Cancer |

## Automated Screening
Screened 10 drugs automatically using a List + Loop.
Result: 8 Passed ✅ | 2 Failed ❌
This proves the screener can handle large libraries like real pharma.

## How to Run
1. Open Google Colab
2. Install RDKit: `!pip install rdkit`
3. Run `drug_screener.py`

## Future Plan
- Test 100+ molecules
- Add ADMET Prediction
- Add Molecular Docking

