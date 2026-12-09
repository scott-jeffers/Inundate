//! Hydraulics for Inundate (design spec Sections 4 to 7).
//!
//! Stage 1a provides the nested Newton solver for the water-level system
//! `V(η) + T η = b` ([`newton`]).

#![forbid(unsafe_code)]

pub mod newton;
