# Old Faithful Interchange — IFC 4.3 Digital Twin

A georeferenced **IFC 4.3 (`IFC4X3_ADD2`)** infrastructure digital twin of the **Old Faithful Interchange & Grand Loop Road Overpass** in Yellowstone National Park, Teton County, Wyoming, USA.

## Overview

| Property | Value |
| --- | --- |
| **File** | `old_faithful_interchange_4x3.ifc` (~2.4 MB, 20,975 STEP entities) |
| **Schema** | `IFC4X3_ADD2` |
| **View Definition** | `Alignment-basedView` |
| **Location** | Yellowstone National Park, Teton County, WY (`44.46119° N, 110.844826° W`) |
| **Model Extent** | `800 m × 800 m` centered on the interchange |
| **Asset Identifier** | FHWA NBI `1570012P0000000` / NPS `1570-012P` |
| **Authoring Tool** | `ForensicBIM InfraModeler 2.1.0` (`IfcOpenShell 0.9.0.post1`) |

## Georeferencing

The model is georeferenced using `IfcProjectedCRS` and `IfcMapConversion`:

- **Projected CRS**: `EPSG:26912` — *NAD83 / UTM zone 12N* (Transverse Mercator, Zone `12N`)
- **Geodetic Datum**: `EPSG:6269` (NAD83)
- **Vertical Datum**: `EPSG:5703` — *NAVD88 height (metres)*
- **Local Origin (`IfcMapConversion`)**:
  - Eastings: `512336.77 m`
  - Northings: `4923107.97 m`
  - Orthogonal Height: `2233.00 m`
  - Scale / Rotation: `1.0` / `0°` (`XAxisAbscissa = 1.0`, `XAxisOrdinate = 0.0`)

## Model Contents

### Spatial & Facility Structure
- **1 `IfcProject`** → **1 `IfcSite`**
- **1 `IfcBridge`** (`9` `IfcBridgePart` entities): *Bridge 1570-012P - Old Faithful Interchange Overpass* — 2-span haunched continuous reinforced concrete Tee-beam overpass carrying Old Faithful Road over Grand Loop Road.
- **3 `IfcRoad` Corridors** (`24` `IfcRoadPart`, `171` `IfcCourse`, `11` `IfcFacilityPartCommon`, `5` `IfcEarthworksFill`):
  - *Highway Corridor - Grand Loop Road (US-20 / US-89 / US-191 / US-287)*
  - *Highway Corridor - Old Faithful Access Road*
  - *Highway Corridor - Old Faithful Interchange Trumpet Ramps & Overpass Approaches*

### Alignments (`11` `IfcAlignment` entities)
- `AL-01` — Grand Loop Road WB
- `AL-02` — Grand Loop Road EB & SE Trunk
- `AL-03` — Old Faithful Overpass Corridor
- `AL-04` — Old Faithful Inbound Road
- `AL-05` — Old Faithful Outbound Road
- `AL-06` — Ramp A (Grand Loop EB Exit to Overpass)
- `AL-07` — Ramp B (270-Deg Trumpet Loop to Grand Loop EB)
- `AL-08` — Ramp C (Outbound Right Lane Slip to Grand Loop WB)
- `AL-09` — Ramp D (Grand Loop WB Slip to Old Faithful Inbound Right Lane)
- `AL-10` — Overpass North Split Outbound Left-Lane Concrete Throat
- `AL-11` — Overpass North Split Inbound Left-Lane Concrete Throat

### Site & Roadside Elements
- **`25` `IfcGeographicElement` entities** — corridor-conforming terrain TIN, riprap, and lodgepole pine stands
- **`16` `IfcSign` entities** — highway signage
- **`6` `IfcRailing` entities** — W-beam guardrails

### Classifications & Property Sets
- **USDOT / FHWA Federal Lands Highway (`FP-14`)** — *FHWA Standard Specifications for Construction of Roads and Bridges on Federal Highway Projects*
- **AASHTO / FHWA `usBridge` (`bSDD`)** — *US Bridge Dictionary* via buildingSMART Data Dictionary (`https://identifier.buildingsmart.org/uri/aashto/usBridge/1`)
- **FHWA NBI Property Sets** — bridge inventory attributes attached to the `IfcBridge` entity

## Data Sources & Attribution

This model was assembled from publicly available U.S. federal and open geospatial datasets:

- **Terrain**: [USGS 3D Elevation Program (3DEP)](https://www.usgs.gov/3d-elevation-program) — 1.0 m resolution DEM (acquisition date: `2022-06-06`)
- **Bridge Inventory**: [USDOT / FHWA National Bridge Inventory (NBI)](https://www.fhwa.dot.gov/bridge/nbi.cfm) — Structure `1570012P0000000` (NPS Asset `1570-012P`)
- **Roads & Land Cover**: [OpenStreetMap](https://www.openstreetmap.org/) contributors (OSM API v0.6)
- **Bridge Classification**: [buildingSMART Data Dictionary (bSDD)](https://www.buildingsmart.org/users/services/buildingsmart-data-dictionary/) — AASHTO / FHWA `usBridge`

## License

This project is licensed under the **MIT License**. Underlying public-domain and open-data sources (USGS 3DEP, FHWA NBI, OpenStreetMap) remain subject to their respective terms and attributions.
