# 3D CAD model

SolidWorks model of the BE-WEC, organized by subsystem: the buoy, the spar-plate, and the power take-off (PTO).

All files are kept in a single folder, `solidworks/`, so that the assemblies keep their references to the parts. Open the main assembly, `WEC(no_LUPA_gen).SLDASM`, to load the complete device.

## Files by subsystem

| Subsystem | File | Description |
|---|---|---|
| **Complete device** | `WEC(no_LUPA_gen).SLDASM` | Main assembly of the BE-WEC |
| | `WEC_topend.SLDASM` | Top-end assembly (T-slotted frame and PTO connection) |
| **Buoy** | `float.SLDPRT` | Buoy body |
| | `t-slot_top.SLDPRT`, `t-slot_side.SLDPRT`, `t-slot_feet.SLDPRT`, `t-slot_connect.SLDPRT` | Aluminum T-slotted frame mounted on the buoy |
| **Spar-plate** | `Spar.SLDPRT` | Spar column (PVC tube) |
| | `Heaveplate.SLDASM` | Heave plate assembly |
| | `Heave1.SLDPRT` | Heave plate |
| | `heave_plate_bolts.SLDPRT` | Heave plate bolts |
| | `spar_heave_inteface.SLDPRT` | Interface between the spar and the heave plate |
| | `PVC_insert.SLDPRT` | PVC insert inside the spar |
| **PTO (PMLG)** | `Generator_coil.SLDPRT` | Coil |
| | `translator_assem.SLDASM` | Magnet assembly |
| | `PVC_translator_OD40[mm].SLDPRT` | PVC rod of the magnet assembly (outer diameter 40 mm) |
| | `translator_connection.SLDASM` | Connection between the magnet assembly and the T-slotted frame |
| | `rod-end_translator.SLDPRT` | Rod end of the magnet assembly |
| | `clevis_bracket.SLDPRT` | Clevis bracket |
| | `93131A440_Zinc-Plated 1004-1045 Carbon Steel Clevis Pin.SLDPRT` | Clevis pin (McMaster-Carr 93131A440) |

In the file names, *translator* refers to the moving part of the PMLG, called the **magnet assembly** in the paper.

## Notes

- Software: SolidWorks.
- The rendering materials and scenes used for the figures are not included.
