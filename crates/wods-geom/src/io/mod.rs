//! Building-footprint input.
//!
//! * [`shapefile`]: ESRI Shapefile reader (`.shp` polygons + `.dbf` attributes).
//! * [`footprints`]: turns raw footprints into solver obstacles (local
//!   coordinates, merged shared walls, filled courtyards, simplified).

pub mod footprints;
pub mod shapefile;
