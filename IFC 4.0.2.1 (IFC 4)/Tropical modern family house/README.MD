Tropical modern family house
============================

A two-storey family house with a hip roof, an upper balcony, an entrance canopy and a carport. The design is
fictional, so the file has no geographic location.

- Author: aich (https://aich.live)
- Export date: 2026-12-28
- Exporter: the IFC4 writer of aich, without manual edits
- Schema: IFC4 (4.0.2.1); the header names the Design Transfer View
- Licence of the design: CC0 1.0

What the file shows
-------------------

- 2 storeys and 13 rooms (`IfcSpace`) that reach the ceiling
- Walls, slabs, columns and beams as extruded solids, with openings as separate `IfcOpeningElement`
- 12 doors and 15 windows that fill their openings, with door and window types and their operation
- The roof, stair, railings and louvres as `IfcTriangulatedFaceSet`; canopies, the carport and
  the plinth are `IfcBuildingElementProxy` with the kind as object type
- Stable `GlobalId` values: exporting the same model again gives the same file

Known limits
------------

- Furniture, plants and the garden are not in the file.
- Foundation walls, and wall parts that close up to a roof, are separate `IfcWall` elements.
- Walls meet at their centre lines and overlap at the corners; there are no `IfcRelConnectsPathElements`.

The file passes the schema and express rule checks of IfcOpenShell 0.9.0.

![The house, rendered from the IFC geometry](tropical-modern-family-house.jpg)
