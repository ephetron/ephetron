//! Time scales, calendars and Earth rotation angles.
//!
//! Dates are two-part Julian dates ([`JulianDate`]). Calendars convert
//! between calendar dates and Julian dates ([`Calendar`]).

pub mod calendar;
pub mod julian;

use std::fmt;

pub use calendar::{Calendar, CalendarDate, hms, seconds_of_day, weekday};
pub use julian::JulianDate;

/// Errors from time-scale conversions and calendar functions.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TimeError {
    /// An argument is invalid: not finite, out of range, or not a date.
    InvalidInput(String),
}

impl fmt::Display for TimeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TimeError::InvalidInput(msg) => f.write_str(msg),
        }
    }
}

impl std::error::Error for TimeError {}
