//! EPA SWMM's math expressions for control rules (`EXPRESSION`, spec 6.2) and groundwater
//! flow (`[GWF]`, spec 8), ported from EPA SWMM 5.2.4 `mathexpr.c` (L. Rossman, US EPA;
//! F. Shang, University of Cincinnati). EPA SWMM 5 is in the public domain.
//!
//! The parser keeps `mathexpr.c`'s grammar exactly, quirks included:
//! - a `-` directly before a digit is part of the number after an operator, `(`, `)` or at
//!   the start, so `(x)-2` is two operands in a row and is refused, as EPA SWMM refuses it;
//! - a leading `-` (at the start or after `(`) negates the whole product that follows, so
//!   `-a*b` is `-(a*b)`, and `^` binds tighter and to the right;
//! - a name is a math function if it is one, else the first named variable it starts with
//!   (EPA SWMM's `match`, ignoring case), else it is refused.
//!
//! Evaluation follows `mathexpr_eval`, with its guards: `SQRT` and `LOG` of a non-positive
//! number give 0, `x^y` is 0 for `x ≤ 0`, `COT` and `LOG10` of 0 give 0, and a result that is
//! not a number becomes 0.

/// A parsed expression.
#[derive(Debug, Clone, PartialEq)]
pub enum Expr {
    /// A number.
    Number(f64),
    /// A named variable, by index.
    Var(usize),
    /// `-x`.
    Neg(Box<Expr>),
    /// A binary operator: `+`, `-`, `*`, `/` or `^`, by EPA SWMM's code (3, 4, 5, 6, 31).
    Binary(u8, Box<Expr>, Box<Expr>),
    /// A math function, by EPA SWMM's code (10 to 28).
    Func(u8, Box<Expr>),
}

/// EPA SWMM's math function names, codes 10 to 28.
const FUNCS: [&str; 19] = [
    "COS", "SIN", "TAN", "COT", "ABS", "SGN", "SQRT", "LOG", "EXP", "ASIN", "ACOS", "ATAN", "ACOT",
    "SINH", "COSH", "TANH", "COTH", "LOG10", "STEP",
];

fn is_digit(c: u8) -> bool {
    c.is_ascii_digit()
}

fn is_letter(c: u8) -> bool {
    c.is_ascii_alphabetic() || c == b'_'
}

/// The lexer and recursive-descent parser of `mathexpr.c`, with its state.
struct Parser<'a> {
    s: &'a [u8],
    pos: usize,
    prev_lex: u8,
    cur_lex: u8,
    bc: i32,
    err: bool,
    fvalue: f64,
    ivar: usize,
    var_index: &'a dyn Fn(&str) -> Option<usize>,
}

impl Parser<'_> {
    fn at(&self, i: usize) -> u8 {
        self.s.get(i).copied().unwrap_or(0)
    }

    /// `getNumber`: digits, a fraction and an exponent, from `pos`; leaves `pos` on the last
    /// character read. A malformed exponent gives 0, as in EPA SWMM.
    fn number(&mut self) -> f64 {
        let len = self.s.len();
        let mut t = String::new();
        let mut errflag = false;
        while self.pos < len && is_digit(self.s[self.pos]) {
            t.push(self.s[self.pos] as char);
            self.pos += 1;
        }
        if self.pos < len {
            if self.s[self.pos] == b'.' {
                t.push('.');
                self.pos += 1;
                while self.pos < len && is_digit(self.s[self.pos]) {
                    t.push(self.s[self.pos] as char);
                    self.pos += 1;
                }
            }
            if self.pos < len && (self.s[self.pos] == b'e' || self.s[self.pos] == b'E') {
                t.push('E');
                self.pos += 1;
                if self.pos >= len {
                    errflag = true;
                } else {
                    if self.s[self.pos] == b'-' || self.s[self.pos] == b'+' {
                        t.push(self.s[self.pos] as char);
                        self.pos += 1;
                    }
                    if self.pos >= len || !is_digit(self.s[self.pos]) {
                        errflag = true;
                    } else {
                        while self.pos < len && is_digit(self.s[self.pos]) {
                            t.push(self.s[self.pos] as char);
                            self.pos += 1;
                        }
                    }
                }
            }
        }
        self.pos = self.pos.wrapping_sub(1);
        if errflag {
            return 0.0;
        }
        atof(&t)
    }

    /// `getOperand`.
    fn operand(&mut self) -> u8 {
        match self.at(self.pos) {
            b'(' => 1,
            b')' => 2,
            b'+' => 3,
            b'-' => {
                if self.pos + 1 < self.s.len()
                    && is_digit(self.at(self.pos + 1))
                    && (self.cur_lex <= 6 || self.cur_lex == 31)
                {
                    self.pos += 1;
                    self.fvalue = -self.number();
                    7
                } else {
                    4
                }
            }
            b'*' => 5,
            b'/' => 6,
            b'^' => 31,
            _ => 0,
        }
    }

    /// `getLex`.
    fn lex(&mut self) -> u8 {
        let len = self.s.len();
        while self.pos < len && self.s[self.pos] == b' ' {
            self.pos += 1;
        }
        if self.pos >= len {
            return 0;
        }
        let mut n = self.operand();
        if n == 0 {
            let c = self.s[self.pos];
            if is_letter(c) {
                let start = self.pos;
                while self.pos < len && (is_letter(self.s[self.pos]) || is_digit(self.s[self.pos]))
                {
                    self.pos += 1;
                }
                let token = std::str::from_utf8(&self.s[start..self.pos]).unwrap_or("");
                self.pos -= 1;
                n = FUNCS
                    .iter()
                    .position(|f| f.eq_ignore_ascii_case(token))
                    .map_or(0, |i| u8::try_from(i + 10).expect("small"));
                if n == 0
                    && let Some(i) = (self.var_index)(token)
                {
                    self.ivar = i;
                    n = 8;
                }
            } else if c == b'.' || is_digit(c) {
                n = 7;
                self.fvalue = self.number();
            }
        }
        self.pos = self.pos.wrapping_add(1);
        self.prev_lex = self.cur_lex;
        self.cur_lex = n;
        n
    }

    /// `getSingleOp`.
    fn single_op(&mut self, lex: &mut u8) -> Option<Expr> {
        let left = if *lex == 1 {
            self.bc += 1;
            self.tree()
        } else {
            if *lex < 7 || *lex == 9 || *lex > 30 {
                self.err = true;
                return None;
            }
            let op = *lex;
            if op == 7 {
                Some(Expr::Number(self.fvalue))
            } else if op == 8 {
                Some(Expr::Var(self.ivar))
            } else {
                // A function, which must be followed by '('.
                *lex = self.lex();
                if *lex != 1 {
                    self.err = true;
                    return None;
                }
                self.bc += 1;
                let arg = self.tree();
                Some(Expr::Func(op, Box::new(arg?)))
            }
        };
        *lex = self.lex();
        if *lex == 31 {
            *lex = self.lex();
            let right = self.single_op(lex);
            return match (left, right) {
                (Some(l), Some(r)) => Some(Expr::Binary(31, Box::new(l), Box::new(r))),
                _ => {
                    self.err = true;
                    None
                }
            };
        }
        left
    }

    /// `getOp`.
    fn op(&mut self, lex: &mut u8) -> Option<Expr> {
        let mut neg = false;
        *lex = self.lex();
        if self.prev_lex == 0 || self.prev_lex == 1 {
            if *lex == 4 {
                neg = true;
                *lex = self.lex();
            } else if *lex == 3 {
                *lex = self.lex();
            }
        }
        let mut left = self.single_op(lex);
        while *lex == 5 || *lex == 6 {
            let op = *lex;
            *lex = self.lex();
            let right = self.single_op(lex);
            if self.err {
                return None;
            }
            left = Some(Expr::Binary(op, Box::new(left?), Box::new(right?)));
        }
        if neg {
            left = Some(Expr::Neg(Box::new(left?)));
        }
        left
    }

    /// `getTree`.
    fn tree(&mut self) -> Option<Expr> {
        let mut lex = 0;
        let mut left = self.op(&mut lex);
        loop {
            if lex == 0 || lex == 2 {
                if lex == 2 {
                    self.bc -= 1;
                }
                break;
            }
            if lex != 3 && lex != 4 {
                self.err = true;
                break;
            }
            let op = lex;
            let right = self.op(&mut lex);
            if self.err {
                break;
            }
            left = match (left, right) {
                (Some(l), Some(r)) => Some(Expr::Binary(op, Box::new(l), Box::new(r))),
                _ => {
                    self.err = true;
                    None
                }
            };
        }
        left
    }
}

/// C's `atof` on what `getNumber` collects: the number, or 0 if it has no digits.
fn atof(t: &str) -> f64 {
    t.parse().unwrap_or(0.0)
}

impl Expr {
    /// Parses `formula` (EPA SWMM `mathexpr_create`). `var_index` finds a named variable's
    /// index from a name. `None` where EPA SWMM's parser fails.
    #[must_use]
    pub fn parse(formula: &str, var_index: &dyn Fn(&str) -> Option<usize>) -> Option<Self> {
        let mut p = Parser {
            s: formula.as_bytes(),
            pos: 0,
            prev_lex: 0,
            cur_lex: 0,
            bc: 0,
            err: false,
            fvalue: 0.0,
            ivar: 0,
            var_index,
        };
        let tree = p.tree();
        if p.bc == 0 && !p.err { tree } else { None }
    }

    /// The value with the named variables' values `var` (EPA SWMM `mathexpr_eval`).
    #[must_use]
    pub fn eval(&self, var: &dyn Fn(usize) -> f64) -> f64 {
        let r = self.value(var);
        if r.is_nan() { 0.0 } else { r }
    }

    /// Whether the expression reads named variable `i`.
    #[must_use]
    pub fn uses_var(&self, i: usize) -> bool {
        match self {
            Self::Number(_) => false,
            Self::Var(k) => *k == i,
            Self::Neg(x) | Self::Func(_, x) => x.uses_var(i),
            Self::Binary(_, a, b) => a.uses_var(i) || b.uses_var(i),
        }
    }

    fn value(&self, var: &dyn Fn(usize) -> f64) -> f64 {
        match self {
            Self::Number(x) => *x,
            Self::Var(i) => var(*i),
            Self::Neg(x) => -x.value(var),
            Self::Binary(op, a, b) => {
                let (r2, r1) = (a.value(var), b.value(var));
                match op {
                    3 => r2 + r1,
                    4 => r2 - r1,
                    5 => r2 * r1,
                    6 => r2 / r1,
                    _ => {
                        if r2 <= 0.0 {
                            0.0
                        } else {
                            r2.powf(r1)
                        }
                    }
                }
            }
            Self::Func(f, x) => {
                let r1 = x.value(var);
                match f {
                    10 => r1.cos(),
                    11 => r1.sin(),
                    12 => r1.tan(),
                    13 => {
                        if r1 == 0.0 {
                            0.0
                        } else {
                            1.0 / r1.tan()
                        }
                    }
                    14 => r1.abs(),
                    15 => {
                        if r1 < 0.0 {
                            -1.0
                        } else if r1 > 0.0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    16 => {
                        if r1 < 0.0 {
                            0.0
                        } else {
                            r1.sqrt()
                        }
                    }
                    17 => {
                        if r1 <= 0.0 {
                            0.0
                        } else {
                            r1.ln()
                        }
                    }
                    18 => r1.exp(),
                    19 => r1.asin(),
                    20 => r1.acos(),
                    21 => r1.atan(),
                    22 => std::f64::consts::FRAC_PI_2 - r1.atan(),
                    23 => (r1.exp() - (-r1).exp()) / 2.0,
                    24 => (r1.exp() + (-r1).exp()) / 2.0,
                    25 => (r1.exp() - (-r1).exp()) / (r1.exp() + (-r1).exp()),
                    26 => (r1.exp() + (-r1).exp()) / (r1.exp() - (-r1).exp()),
                    27 => {
                        if r1 == 0.0 {
                            0.0
                        } else {
                            r1.log10()
                        }
                    }
                    _ => {
                        if r1 <= 0.0 {
                            0.0
                        } else {
                            1.0
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vars(name: &str) -> Option<usize> {
        // EPA SWMM's match: the token starts with the variable's name, ignoring case.
        ["XA", "Y"]
            .iter()
            .position(|v| name.to_ascii_uppercase().starts_with(v))
    }

    fn eval(f: &str) -> Option<f64> {
        Expr::parse(f, &vars).map(|e| e.eval(&|i| [2.0, 3.0][i]))
    }

    #[test]
    fn grammar_and_quirks_follow_epa_swmm() {
        assert_eq!(eval("1 + 2*3"), Some(7.0));
        assert_eq!(eval("(1 + 2)*3"), Some(9.0));
        assert_eq!(eval("2^3^2"), Some(512.0));
        assert_eq!(eval("-xa*y"), Some(-6.0));
        // "-2" is a number, and EPA SWMM's x^y is 0 for x ≤ 0.
        assert_eq!(eval("-2^2"), Some(0.0));
        assert_eq!(eval("y - -2*y"), Some(9.0));
        assert_eq!(eval("-xa^2"), Some(-4.0));
        assert_eq!(eval("y - 2"), Some(1.0));
        assert_eq!(eval("y-2"), Some(1.0));
        assert_eq!(eval("2*-3"), Some(-6.0));
        assert_eq!(eval("2^-1"), Some(0.5));
        assert_eq!(eval("1.5e1 + .5"), Some(15.5));
        assert_eq!(eval("xa1 + 1"), Some(3.0)); // "XA1" starts with "XA"
        assert_eq!(eval("SQRT(xa*8)"), Some(4.0));
        assert_eq!(eval("step(y - 4) + sgn(-y)"), Some(-1.0));
        // EPA SWMM's guards.
        assert_eq!(eval("sqrt(-1) + log(0) + (-8)^(1/3) + log10(0)"), Some(0.0));
        assert_eq!(eval("asin(2)"), Some(0.0));
        // Refused, as by EPA SWMM.
        for f in [
            "(y)-2", "(1 + 2", "1 + 2)", "z + 1", "sqrt 4", "1 2", "", "y - -y",
        ] {
            assert_eq!(eval(f), None, "{f}");
        }
    }
}
