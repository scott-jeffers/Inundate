//! ESRI ASCII grids (spec 7, surfaces from terrain): a header of `ncols`, `nrows`,
//! `xllcorner` (or `xllcenter`), `yllcorner` (or `yllcenter`), `cellsize` and an optional
//! `NODATA_value`, then the rows from north to south.

use super::ModelError;

/// A raster read from an ESRI ASCII grid, with rows stored from south to north.
#[derive(Debug, Clone, PartialEq)]
pub struct AsciiGrid {
    /// Columns.
    pub ncols: usize,
    /// Rows.
    pub nrows: usize,
    /// x of the west edge.
    pub x0: f64,
    /// y of the south edge.
    pub y0: f64,
    /// Pixel size.
    pub cellsize: f64,
    /// Values, row-major from the south row: `values[r * ncols + c]`; `None` where no data.
    pub values: Vec<Option<f64>>,
}

impl AsciiGrid {
    /// Reads the grid from its text.
    ///
    /// # Errors
    ///
    /// [`ModelError::Parse`] for a malformed header or the wrong number of values.
    pub fn parse(text: &str) -> Result<Self, ModelError> {
        let bad = |m: String| ModelError::Parse(format!("ASCII grid: {m}"));
        let mut tokens = text.split_ascii_whitespace().peekable();
        let (mut ncols, mut nrows, mut cellsize) = (None, None, None);
        let (mut x, mut y, mut centred) = (None, None, (false, false));
        let mut nodata: Option<f64> = None;
        while let Some(&t) = tokens.peek() {
            if t.parse::<f64>().is_ok() {
                break;
            }
            let key = t.to_ascii_lowercase();
            tokens.next();
            let v: f64 = tokens
                .next()
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| bad(format!("no value for {key}")))?;
            match key.as_str() {
                "ncols" => ncols = Some(v),
                "nrows" => nrows = Some(v),
                "xllcorner" => x = Some(v),
                "xllcenter" => (x, centred.0) = (Some(v), true),
                "yllcorner" => y = Some(v),
                "yllcenter" => (y, centred.1) = (Some(v), true),
                "cellsize" => cellsize = Some(v),
                "nodata_value" => nodata = Some(v),
                _ => return Err(bad(format!("unknown header {key}"))),
            }
        }
        let count = |v: Option<f64>, what: &str| -> Result<usize, ModelError> {
            match v {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                Some(n) if n >= 1.0 && n.fract() == 0.0 => Ok(n as usize),
                _ => Err(bad(format!("{what} must be a positive whole number"))),
            }
        };
        let (ncols, nrows) = (count(ncols, "ncols")?, count(nrows, "nrows")?);
        let cellsize = cellsize
            .filter(|c| c.is_finite() && *c > 0.0)
            .ok_or_else(|| bad("cellsize must be positive".into()))?;
        let (Some(mut x0), Some(mut y0)) = (x, y) else {
            return Err(bad("needs xllcorner and yllcorner".into()));
        };
        if centred.0 {
            x0 -= 0.5 * cellsize;
        }
        if centred.1 {
            y0 -= 0.5 * cellsize;
        }
        let mut north_first = Vec::with_capacity(ncols * nrows);
        for t in tokens {
            let v: f64 = t
                .parse()
                .map_err(|_| bad(format!("value {t} is not a number")))?;
            north_first.push((Some(v) != nodata && v.is_finite()).then_some(v));
        }
        if north_first.len() != ncols * nrows {
            return Err(bad(format!(
                "{} values for {ncols} × {nrows} pixels",
                north_first.len()
            )));
        }
        let values = north_first
            .chunks(ncols)
            .rev()
            .flat_map(<[Option<f64>]>::to_vec)
            .collect();
        Ok(Self {
            ncols,
            nrows,
            x0,
            y0,
            cellsize,
            values,
        })
    }

    /// The value of the pixel holding `(x, y)`; `None` outside the grid or where no data.
    #[must_use]
    pub fn at(&self, x: f64, y: f64) -> Option<f64> {
        let (c, r) = (
            ((x - self.x0) / self.cellsize).floor(),
            ((y - self.y0) / self.cellsize).floor(),
        );
        #[allow(clippy::cast_precision_loss)]
        if c < 0.0 || r < 0.0 || c >= self.ncols as f64 || r >= self.nrows as f64 {
            return None;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        self.values[r as usize * self.ncols + c as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_rows_from_the_north() {
        let g = AsciiGrid::parse(
            "ncols 3\nnrows 2\nxllcorner 10\nyllcorner 20\ncellsize 2\nNODATA_value -9999\n\
             1 2 3\n4 -9999 6\n",
        )
        .unwrap();
        assert_eq!(g.at(10.5, 20.5), Some(4.0)); // south-west pixel: the last row
        assert_eq!(g.at(15.9, 23.9), Some(3.0)); // north-east
        assert_eq!(g.at(12.5, 21.0), None); // no data
        assert_eq!(g.at(9.9, 21.0), None); // outside
        assert!(
            AsciiGrid::parse("ncols 3\nnrows 2\nxllcorner 0\nyllcorner 0\ncellsize 1\n1 2")
                .is_err()
        );
    }
}
