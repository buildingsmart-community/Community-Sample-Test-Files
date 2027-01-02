# IFC4 pump identification — required data versus uniqueness
**Export date:** 2 January 2027. **Original author and rights holder:** BIMCheck Consulting / Winter Fernandes.

## What this example demonstrates
These three tiny IFC4 files are created from scratch, with synthetic equipment names, tags and serial numbers, without product geometry, customer data, supplier details or external proprietary files. No model view definition (MVD) is claimed. Each file contains three IfcPump occurrences in a simple spatial hierarchy. A shared IDS 1.0 specification requires each applicable pump to have a Tag and an occurrence-level Pset_ManufacturerOccurrence.SerialNumber of type IFCIDENTIFIER.

A separate, deliberately project-defined acceptance rule requires Tag uniqueness among the three pump occurrences. This is **not** an IDS 1.0 or IFC schema requirement and is not included in the IDS. It is useful when the asset register uses that key to identify equipment. It does not assert that the values are genuine manufacturer identifiers or that the file is suitable for contractual handover.

## Expected and observed behavior (2 January 2027)

| IFC file | IFC schema/EXPRESS errors observed | IDS passing pumps | Unique-tag occurrences | Duplicate-tag occurrences | IDS overall |
|---|---:|---:|---:|---:|---|
| complete.ifc | 0 | 3/3 | 3/3 | 0 | PASS |
| duplicate-tag.ifc | 0 | 3/3 | 1/3 | 2 | PASS |
| duplicate-tag-and-missing-serial.ifc | 0 | 2/3 | 1/3 | 2 | FAIL |

Data content and IDs are synthetic; these are tests, not findings from real assets. Local validation: IfcOpenShell 0.8.4 (including EXPRESS rules) and IfcTester 0.8.4 (IDS XML schema validation on reading and model validation). The number of pumps passing all requirements is the applicable set minus the set failing any requirement. An independent simple exact-string count checks Tag uniqueness. The denominator is the three in-scope pump occurrences of each individual file. This is not certification of software, IFC exchange views, or a safety or regulatory claim. The missing property is an intentional information-delivery defect in the third file; the second file has an intentionally duplicated business identifier but all IDS requirements pass.

## How to use
1. Open one IFC file and the common IDS in an IDS 1.0 checking tool that supports IFC4.
2. Compare applicable and failed elements with the table.
3. Export the Tags of the pump occurrences and count exact non-empty strings within the file. In a real project, agree on the scope, comparison method including case/whitespace normalization, and acceptance criteria first.
4. Compare with the external acceptance check above. If another tool produces different results, inspect its version, schema support, specification applicability and reporting semantics before drawing conclusions.

References:
- [IFC4 ADD2 TC1 IfcElement (Tag)](https://standards.buildingsmart.org/IFC/RELEASE/IFC4/ADD2_TC1/HTML/schema/ifcproductextension/lexical/ifcelement.htm)
- [IFC4 ADD2 TC1 Pset_ManufacturerOccurrence](https://standards.buildingsmart.org/IFC/RELEASE/IFC4/ADD2_TC1/HTML/schema/ifcsharedfacilitieselements/pset/pset_manufactureroccurrence.htm)
- [IDS standard and repository](https://github.com/buildingSMART/IDS)
- [IDS discussion on uniqueness / scope, #398](https://github.com/buildingSMART/IDS/discussions/398)
- [IDS 1.0 validator schema identifier](https://standards.buildingsmart.org/IDS/1.0/ids.xsd)

## Licensing
The three original IFC sample files and pump-identification.ids are released by BIMCheck Consulting / Winter Fernandes under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). Suggested attribution: “IFC4 pump identification — required data versus uniqueness”, BIMCheck Consulting / Winter Fernandes, CC BY 4.0. The IFC and IDS standards themselves and third-party tools retain their own terms.
