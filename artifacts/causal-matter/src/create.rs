//! Generative mode. See CREATOR.md for the reference law and observer budget.
pub mod counts;
mod fluid;
mod spatial;
pub mod tape;
pub use fluid::{Batch, Event, Geometry, Layer, Region, Reservoirs, Spec, State, World};
pub use spatial::{Balance, Block, Cost, Cut, Location};
pub mod catalyst;
mod sections;
pub use sections::Sections;
