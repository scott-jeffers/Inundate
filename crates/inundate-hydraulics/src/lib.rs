//! Hydraulics for Inundate (design spec Sections 4 to 7).
//!
//! Stage 1a provides the nested Newton solver for the water-level system
//! `V(η) + T η = b` ([`newton`]), and one semi-implicit time step on a network of volumes and
//! circular conduits ([`step`]).

#![forbid(unsafe_code)]

pub mod culvert;
pub mod explicit;
pub mod newton;
pub mod section;
pub mod step;
mod swmm5;
