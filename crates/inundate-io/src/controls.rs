//! EPA SWMM control rules (`[CONTROLS]`) and pump startup and shutoff depths (spec 6.2), ported
//! from EPA SWMM 5.2.4 `controls.c` (rule syntax, premises, actions, priorities, modulated
//! and PID settings) and `routing.c` / `link.c` (`evaluateControlRules`,
//! `link_setTargetSetting`, `link_setSetting`). EPA SWMM 5 is in the public domain.
//!
//! Rules are evaluated between steps, on the levels and flows at the start of the step, as
//! EPA SWMM does at the start of each routing step. Values are compared in the file's units.

use std::collections::HashMap;

use inundate_geom::Section;
use inundate_hydraulics::section::{critical_depth, normal_depth};
use inundate_hydraulics::step::{End, State, StructureKind};

use crate::inp::FT;
use crate::mathexpr::Expr;
use crate::{Gate, Model, SEGMENT_MARK};

/// Cubic feet per second in m³/s.
const CFS: f64 = FT * FT * FT;

/// Seconds per day.
const DAY: f64 = 86_400.0;

/// How far EPA SWMM's control clock runs ahead of the routing time, s: `getDateTime`
/// (`swmm5.c`) adds 1 ms, so a premise such as `TIME > 1` is already true at the step that
/// starts at 1 h.
const CLOCK_LEAD: f64 = 0.001;

/// A link whose setting the controls change: its network index and its kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Controlled {
    Pump,
    Outlet,
    Orifice,
    Weir,
    Conduit,
}

/// What a premise reads.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Var {
    /// A node: a volume (by index) or an outfall (by index into `Model::outfalls`).
    Node { node: NodeRef, attr: NodeAttr },
    /// A link from the file, by network link index.
    Link { link: usize, attr: LinkAttr },
    /// The simulation clock.
    Sim(SimAttr),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NodeRef {
    Volume(usize),
    Outfall(usize),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NodeAttr {
    Depth,
    Head,
    Inflow,
    Volume,
    MaxDepth,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LinkAttr {
    Flow,
    Status,
    Setting,
    TimeOpen,
    TimeClosed,
    Depth,
    FullFlow,
    FullDepth,
    Length,
    Slope,
    Velocity,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SimAttr {
    Time,
    Date,
    ClockTime,
    Day,
    Month,
    DayOfYear,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Rel {
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Rhs {
    Value(f64),
    Var(Var),
}

/// A premise's left-hand side: a variable, or a math expression (by index).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Lhs {
    Var(Var),
    Expr(usize),
}

#[derive(Debug, Clone, PartialEq)]
struct Premise {
    or: bool,
    lhs: Lhs,
    rel: Rel,
    rhs: Rhs,
}

/// EPA SWMM's `MISSING` value code (`consts.h`), which a missing variable takes inside an
/// expression.
const MISSING: f64 = -1.0e10;

/// EPA SWMM's `FUDGE`, ft.
const FUDGE_FT: f64 = 0.0001;

/// A conduit as EPA SWMM's dynamic wave sees it after `conduit_validate` (spec 6.2): with an
/// adverse slope it is reversed, so `n1` is the end its positive flow leaves.
#[derive(Debug, Clone, PartialEq)]
struct ConduitGeom {
    /// End nodes and their inverts, m.
    n1: NodeRef,
    n2: NodeRef,
    inv1: f64,
    inv2: f64,
    /// Invert offsets, m (≥ 0).
    off1: f64,
    off2: f64,
    section: Section,
    /// Length, m.
    length: f64,
    /// Manning's n.
    n: f64,
    /// Slope (positive), as `conduit_getSlope` and `conduit_reverse` leave it.
    slope: f64,
    /// Full flow, ft³/s, as `conduit_validate` computes it.
    q_full_cfs: f64,
    /// −1 if reversed: its flow is −1 times the reported flow.
    direction: f64,
}

/// How an action's setting is found (`controls.c`, `setActionSetting`).
#[derive(Debug, Clone, PartialEq)]
enum Setting {
    Fixed,
    /// A control curve of the last premise's left-hand value.
    Curve(Vec<(f64, f64)>),
    /// A time series, `(s from the start, value)`, held beyond its ends.
    Series(Vec<(f64, f64)>),
    /// A PID controller: gain, integral and derivative times (minutes), and the relative
    /// errors of the two previous evaluations.
    Pid {
        kp: f64,
        ki: f64,
        kd: f64,
        e1: f64,
        e2: f64,
    },
}

#[derive(Debug, Clone, PartialEq)]
struct Action {
    /// Index into [`Controls::links`].
    target: usize,
    value: f64,
    setting: Setting,
}

#[derive(Debug, Clone, PartialEq)]
struct Rule {
    id: String,
    priority: f64,
    premises: Vec<Premise>,
    then: Vec<Action>,
    otherwise: Vec<Action>,
}

/// A link whose setting may change: a pump or an outlet, or an orifice, weir or conduit that
/// an action names.
#[derive(Debug, Clone, PartialEq)]
struct Link {
    /// Network link index (a split conduit's middle segment).
    link: usize,
    kind: Controlled,
    /// An orifice's or weir's law at any setting.
    gate: Option<Gate>,
    /// A conduit's segments, by network link index.
    segments: Vec<usize>,
    /// EPA SWMM's `setting` and `targetSetting`.
    setting: f64,
    target: f64,
    /// When it last changed between open and closed, s from the start (EPA SWMM's
    /// `timeLastSet`, initially midnight of the start date).
    last_set: f64,
    /// A pump's startup and shutoff depths, m, its inlet volume and the inlet's invert, m.
    switch: Option<(f64, f64, usize, f64)>,
}

/// Control rules and pump switches of a `.inp` model, with their state.
#[derive(Debug, Clone, PartialEq)]
pub struct Controls {
    rules: Vec<Rule>,
    links: Vec<Link>,
    /// Rule evaluation interval, s (`RULE_STEP`; 0 evaluates at every step).
    pub rule_step: f64,
    /// Start time of the next rule evaluation, s from the start.
    next_rule: f64,
    /// Seconds from the start date's midnight to the simulation start.
    start_clock: f64,
    /// The start date, in days of `inp::date_days`.
    start_day: i64,
    us_units: bool,
    /// EPA SWMM's `ControlValue` and `SetPoint`: the two sides of the last comparison.
    control_value: f64,
    set_point: f64,
    /// Each node's external inflow at the start of the previous step, m³/s (EPA SWMM's
    /// `newLatFlow` when the rules are evaluated).
    last_inflow: Vec<f64>,
    /// Named variables (`VARIABLE`), in file order.
    variables: Vec<(String, Var)>,
    /// Math expressions (`EXPRESSION`), in file order.
    expressions: Vec<(String, Expr)>,
    /// The file's conduits, by network link index (a split conduit's middle segment).
    conduits: HashMap<usize, ConduitGeom>,
    /// EPA SWMM's full depth of each volume and each outfall, m (`MAXDEPTH`).
    max_depth: Vec<f64>,
    outfall_max_depth: Vec<f64>,
    /// Whether depths in a conduit may exceed its full depth (`SURCHARGE_METHOD SLOT`).
    slot: bool,
    /// Gravity, m/s².
    g: f64,
}

/// A conduit from the file, for the premises on conduits (spec 6.2).
#[derive(Debug, Clone, PartialEq)]
pub struct ConduitFacts {
    /// Upstream and downstream node ids, as in the file.
    pub from: String,
    /// Downstream node id.
    pub to: String,
    /// Cross-section.
    pub section: Section,
    /// Length, m.
    pub length: f64,
    /// Manning's n.
    pub n: f64,
    /// Inlet and outlet offsets above the node inverts, m.
    pub in_offset: f64,
    /// Outlet offset, m.
    pub out_offset: f64,
}

/// The lesser of a conduit's normal and critical depths at flow `q` (getFlowClass's
/// `ycMin`), m.
fn fall_min(section: &Section, g: &ConduitGeom, q: f64, grav: f64) -> f64 {
    let yc = critical_depth(section, q, grav).min(section.depth());
    let yn = normal_depth(section, g.n, g.slope, q);
    yn.min(yc)
}

/// EPA SWMM's `match`: whether `s` starts with `word`, ignoring case (a word that is empty
/// never matches).
fn starts_with_word(s: &str, word: &str) -> bool {
    !word.is_empty()
        && s.to_ascii_uppercase()
            .starts_with(&word.to_ascii_uppercase())
}

/// EPA SWMM's `findmatch`: the index of the first keyword that `token` starts with, ignoring
/// case.
fn find_match(token: &str, words: &[&str]) -> Option<usize> {
    let t = token.to_ascii_uppercase();
    words.iter().position(|w| t.starts_with(w))
}

/// EPA SWMM's `datetime_strToTime`: decimal hours or `H:MM[:SS]`, as days.
fn str_to_time(s: &str) -> Option<f64> {
    if let Ok(h) = s.parse::<f64>() {
        return Some(h / 24.0);
    }
    let p: Vec<&str> = s.split(':').collect();
    let n = |i: usize| p.get(i).map_or(Some(0), |v| v.parse::<i64>().ok());
    let (h, m, sec) = (n(0)?, n(1)?, n(2)?);
    if h < 0 || m < 0 || sec < 0 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    Some((h * 3600 + m * 60 + sec) as f64 / DAY)
}

/// `(year, month, day)` of a day number of `inp::date_days`.
fn civil(day: i64) -> (i64, i64, i64) {
    // Inverse of date_days: days = 365 y' + y'/4 − y'/100 + y'/400 + (153 (m' − 3) + 2)/5 + d,
    // with March-based months m' = 3..14 of year y'.
    let mut y = (day * 400) / 146_097;
    let base = |y: i64| 365 * y + y / 4 - y / 100 + y / 400;
    while base(y + 1) < day {
        y += 1;
    }
    while base(y) >= day {
        y -= 1;
    }
    let doy = day - base(y); // 1-based day from March 1
    let mut m = 3;
    while m < 14 && (153 * (m + 1 - 3) + 2) / 5 < doy {
        m += 1;
    }
    let d = doy - (153 * (m - 3) + 2) / 5;
    if m > 12 {
        (y + 1, m - 12, d)
    } else {
        (y, m, d)
    }
}

/// Day of the year, 1-based.
fn day_of_year(day: i64) -> i64 {
    let (y, _, _) = civil(day);
    day - crate::inp::date_days(&format!("1/1/{y}")).expect("valid date") + 1
}

/// EPA SWMM's `datetime_dayOfWeek`: Sunday = 1, …, Saturday = 7.
fn day_of_week(day: i64) -> i64 {
    // 1 January 2000 was a Saturday.
    let sat = crate::inp::date_days("1/1/2000").expect("valid date");
    (day - sat + 6).rem_euclid(7) + 1
}

/// What [`Controls::parse`] needs from the rest of the file.
pub struct Context<'a> {
    /// The model, built from the rest of the file.
    pub model: &'a Model,
    /// Whether the file is in US units.
    pub us_units: bool,
    /// The simulation start's day (of `inp::date_days`).
    pub start_day: i64,
    /// Seconds from that day's midnight to the start.
    pub start_clock: f64,
    /// Curves by name, as `(x, y)` in the file's units.
    pub curves: &'a HashMap<String, Vec<(f64, f64)>>,
    /// Time series by name, `(s from the start, value)`.
    pub series: &'a HashMap<String, Vec<(f64, f64)>>,
    /// The file's conduits by id.
    pub conduits: &'a HashMap<String, ConduitFacts>,
    /// EPA SWMM's full depth of each junction, storage unit and outfall by id, m: its
    /// maximum depth, raised to the crowns of its links as `link_validate` raises it.
    pub max_depths: &'a HashMap<String, f64>,
    /// `MIN_SLOPE`, as a fraction (0 if not set).
    pub min_slope: f64,
    /// Whether `SURCHARGE_METHOD` is `SLOT`.
    pub slot: bool,
    /// Gravity, m/s².
    pub g: f64,
}

const RULE_WORDS: [&str; 9] = [
    "RULE",
    "IF",
    "AND",
    "OR",
    "THEN",
    "ELSE",
    "PRIORITY",
    "VARIABLE",
    "EXPRESSION",
];
const OBJECT_WORDS: [&str; 9] = [
    "GAGE",
    "NODE",
    "LINK",
    "CONDUIT",
    "PUMP",
    "ORIFICE",
    "WEIR",
    "OUTLET",
    "SIMULATION",
];
const ATTRIB_WORDS: [&str; 21] = [
    "DEPTH",
    "MAXDEPTH",
    "HEAD",
    "VOLUME",
    "INFLOW",
    "FLOW",
    "FULLFLOW",
    "FULLDEPTH",
    "STATUS",
    "SETTING",
    "LENGTH",
    "SLOPE",
    "VELOCITY",
    "TIMEOPEN",
    "TIMECLOSED",
    "TIME",
    "DATE",
    "CLOCKTIME",
    "DAYOFYEAR",
    "DAY",
    "MONTH",
];

impl Controls {
    /// Reads `[CONTROLS]` (one clause per line, tokens split on blanks) and sets up the pumps'
    /// switches from the model.
    ///
    /// # Errors
    ///
    /// A message naming the line, for anything EPA SWMM refuses, and for what Inundate does not
    /// read yet: named variables and expressions, rain gages, junction volumes, and conduit
    /// depths, velocities and full flows.
    #[allow(clippy::too_many_lines)]
    pub fn parse(lines: &[Vec<String>], cx: &Context) -> Result<Self, String> {
        let m = cx.model;
        let nc = m.net.conduits.len();
        // Controllable links: the file's pumps and outlets.
        let mut links = Vec::new();
        let mut controlled: HashMap<usize, usize> = HashMap::new();
        for (j, id) in m.link_ids.iter().enumerate() {
            let Some(st) = j.checked_sub(nc).and_then(|s| m.net.structures.get(s)) else {
                continue;
            };
            let kind = match &st.kind {
                StructureKind::Pump { .. } | StructureKind::DepthPump { .. } => Controlled::Pump,
                StructureKind::Rating(_) => Controlled::Outlet,
                _ => continue,
            };
            // The initial setting: a pump's status in the file, an outlet fully open.
            let setting = match &st.kind {
                StructureKind::Pump { setting, .. } | StructureKind::DepthPump { setting, .. } => {
                    *setting
                }
                StructureKind::Rating(r) => r.setting,
                _ => unreachable!("pumps and outlets"),
            };
            let _ = id;
            let switch = m
                .pump_switches
                .iter()
                .find(|s| s.structure == j - nc)
                .map(|s| (s.on_depth, s.off_depth, s.inlet, s.invert));
            controlled.insert(j, links.len());
            links.push(Link {
                link: j,
                kind,
                gate: None,
                segments: Vec::new(),
                setting,
                target: setting,
                last_set: -cx.start_clock,
                switch,
            });
        }
        let link_of = |id: &str| m.link_ids.iter().position(|l| l == id);
        let node_of = |id: &str| -> Option<NodeRef> {
            if let Some(i) = m.node_ids.iter().position(|n| n == id) {
                return Some(NodeRef::Volume(i));
            }
            m.outfalls
                .iter()
                .position(|o| o.id == id)
                .map(NodeRef::Outfall)
        };
        let invert = |r: NodeRef| match r {
            NodeRef::Volume(i) => m.node_inverts[i],
            NodeRef::Outfall(o) => m.outfalls[o].invert,
        };
        // The file's conduits as EPA SWMM's dynamic wave sees them (link.c, conduit_validate,
        // conduit_getSlope and conduit_reverse), in feet where EPA SWMM computes in feet.
        let mut conduits = HashMap::new();
        for (id, c) in cx.conduits {
            let (Some(link), Some(a), Some(b)) = (link_of(id), node_of(&c.from), node_of(&c.to))
            else {
                continue;
            };
            let (off_a, off_b) = (c.in_offset.max(0.0), c.out_offset.max(0.0));
            let (e1, e2) = (invert(a) + off_a, invert(b) + off_b);
            let length = c.length / FT;
            let delta = ((e1 - e2).abs() / FT).max(0.001);
            let mut slope = if delta >= length {
                delta / length
            } else {
                delta / (length * length - delta * delta).sqrt()
            };
            if cx.min_slope > 0.0 && slope < cx.min_slope {
                slope = cx.min_slope;
            }
            // Full flow, PHI A R^(2/3) √S / n with PHI = 1.486 (xsect.c sFull; link.c beta).
            let d = c.section.depth();
            let a_full = c.section.area(d) / (FT * FT);
            let r_full = c.section.area(d) / c.section.perimeter(d) / FT;
            let q_full_cfs = 1.486 * a_full * r_full.powf(2.0 / 3.0) * slope.sqrt() / c.n;
            // An adverse conduit is reversed.
            let ((n1, off1), (n2, off2), direction) = if e1 < e2 {
                ((b, off_b), (a, off_a), -1.0)
            } else {
                ((a, off_a), (b, off_b), 1.0)
            };
            conduits.insert(
                link,
                ConduitGeom {
                    n1,
                    n2,
                    inv1: invert(n1),
                    inv2: invert(n2),
                    off1,
                    off2,
                    section: c.section.clone(),
                    length: c.length,
                    n: c.n,
                    slope,
                    q_full_cfs,
                    direction,
                },
            );
        }
        let full_depth = |id: &str| cx.max_depths.get(id).copied().unwrap_or(0.0);
        let max_depth: Vec<f64> = m.node_ids.iter().map(|id| full_depth(id)).collect();
        let outfall_max_depth: Vec<f64> = m.outfalls.iter().map(|o| full_depth(&o.id)).collect();
        let mut variables: Vec<(String, Var)> = Vec::new();
        let mut expressions: Vec<(String, Expr)> = Vec::new();

        let mut rules: Vec<Rule> = Vec::new();
        // EPA SWMM's InputState: which clause may come next.
        #[derive(PartialEq, Clone, Copy)]
        enum State {
            Start,
            Rule,
            If,
            Then,
            Else,
            Priority,
        }
        let mut state = State::Start;
        for tok in lines {
            let line = tok.join(" ");
            let err = |m: &str| format!("[CONTROLS] {m}: {line}");
            let Some(kw) = find_match(&tok[0], &RULE_WORDS) else {
                return Err(err("not a rule clause"));
            };
            let after = |n: usize| {
                tok.get(n)
                    .is_some_and(|t| find_match(t, &RULE_WORDS).is_some())
            };
            match kw {
                0 => {
                    if tok.len() != 2 {
                        return Err(err("RULE needs a name and nothing else"));
                    }
                    if rules.iter().any(|r| r.id.eq_ignore_ascii_case(&tok[1])) {
                        return Err(err("duplicate rule name"));
                    }
                    rules.push(Rule {
                        id: tok[1].clone(),
                        priority: 0.0,
                        premises: Vec::new(),
                        then: Vec::new(),
                        otherwise: Vec::new(),
                    });
                    state = State::Rule;
                }
                1..=3 => {
                    // IF, AND (premise or action), OR.
                    let premise = match (kw, state) {
                        (1, State::Rule) => {
                            state = State::If;
                            true
                        }
                        (2 | 3, State::If) => true,
                        (2, State::Then | State::Else) => false,
                        _ => return Err(err("clause out of order")),
                    };
                    let rule = rules.last_mut().expect("in a rule");
                    if premise {
                        let p = Self::premise(
                            tok,
                            kw == 3,
                            &link_of,
                            &node_of,
                            &variables,
                            &expressions,
                        )
                        .map_err(|e| err(&e))?;
                        rule.premises.push(p);
                    } else {
                        let a = Self::action(tok, &link_of, &mut controlled, &mut links, cx)
                            .map_err(|e| err(&e))?;
                        if after(a.1) {
                            return Err(err("another clause on the same line"));
                        }
                        if state == State::Then {
                            rule.then.push(a.0);
                        } else {
                            rule.otherwise.push(a.0);
                        }
                    }
                }
                4 | 5 => {
                    let ok = (kw == 4 && state == State::If) || (kw == 5 && state == State::Then);
                    if !ok {
                        return Err(err("clause out of order"));
                    }
                    let a = Self::action(tok, &link_of, &mut controlled, &mut links, cx)
                        .map_err(|e| err(&e))?;
                    if after(a.1) {
                        return Err(err("another clause on the same line"));
                    }
                    let rule = rules.last_mut().expect("in a rule");
                    if kw == 4 {
                        state = State::Then;
                        rule.then.push(a.0);
                    } else {
                        state = State::Else;
                        rule.otherwise.push(a.0);
                    }
                }
                6 => {
                    if !matches!(state, State::Then | State::Else) {
                        return Err(err("clause out of order"));
                    }
                    if tok.len() != 2 {
                        return Err(err("PRIORITY needs one number"));
                    }
                    let p = tok[1].parse::<f64>().map_err(|_| err("bad priority"))?;
                    rules.last_mut().expect("in a rule").priority = p;
                    state = State::Priority;
                }
                // VARIABLE name = Object id Attribute | SIMULATION Attribute
                // (controls_addVariable).
                7 => {
                    if tok.len() < 5 {
                        return Err(err("too few items"));
                    }
                    if ATTRIB_WORDS.iter().any(|a| a.eq_ignore_ascii_case(&tok[1])) {
                        return Err(err("a variable cannot be named after an attribute"));
                    }
                    if !starts_with_word(&tok[2], "=") {
                        return Err(err("expected ="));
                    }
                    if !starts_with_word(&tok[3], "SIMULATION") && tok.len() < 6 {
                        return Err(err("too few items"));
                    }
                    let mut n = 3;
                    let v = Self::variable(tok, &mut n, &link_of, &node_of).map_err(|e| err(&e))?;
                    variables.push((tok[1].clone(), v));
                }
                // EXPRESSION name = formula (controls_addExpression): the formula may use
                // variables named before it.
                _ => {
                    if tok.len() < 4 {
                        return Err(err("too few items"));
                    }
                    let formula = tok[3..].join(" ");
                    let lookup = |name: &str| {
                        variables
                            .iter()
                            .position(|(v, _)| starts_with_word(name, v))
                    };
                    let e = Expr::parse(&formula, &lookup)
                        .ok_or_else(|| err("not a valid math expression"))?;
                    expressions.push((tok[1].clone(), e));
                }
            }
        }
        let nv = m.net.volumes.len();
        Ok(Self {
            rules,
            links,
            rule_step: 0.0,
            next_rule: 0.0,
            start_clock: cx.start_clock,
            start_day: cx.start_day,
            us_units: cx.us_units,
            control_value: 0.0,
            set_point: 0.0,
            last_inflow: vec![0.0; nv],
            variables,
            expressions,
            conduits,
            max_depth,
            outfall_max_depth,
            slot: cx.slot,
            g: cx.g,
        })
    }

    /// Parses `Object Id Attribute` (or `SIMULATION Attribute`) from `tok[*n]`, leaving `*n` on
    /// the attribute (EPA SWMM `getPremiseVariable`).
    fn variable(
        tok: &[String],
        n: &mut usize,
        link_of: &dyn Fn(&str) -> Option<usize>,
        node_of: &dyn Fn(&str) -> Option<NodeRef>,
    ) -> Result<Var, String> {
        let obj = find_match(&tok[*n], &OBJECT_WORDS)
            .ok_or_else(|| format!("unknown object {}", tok[*n]))?;
        let name = if obj == 8 {
            None
        } else {
            *n += 1;
            Some(tok.get(*n).ok_or("too few items")?.as_str())
        };
        *n += 1;
        let at = tok.get(*n).ok_or("too few items")?;
        if obj == 0 {
            return Err("rain gage premises are not read: Inundate has no rainfall yet".into());
        }
        let attr =
            find_match(at, &ATTRIB_WORDS).ok_or_else(|| format!("unknown attribute {at}"))?;
        let word = ATTRIB_WORDS[attr];
        match obj {
            1 => {
                let id = name.expect("named");
                let node = node_of(id).ok_or_else(|| format!("unknown node {id}"))?;
                let attr = match word {
                    "DEPTH" => NodeAttr::Depth,
                    "HEAD" => NodeAttr::Head,
                    "INFLOW" => NodeAttr::Inflow,
                    "VOLUME" => NodeAttr::Volume,
                    "MAXDEPTH" => NodeAttr::MaxDepth,
                    _ => return Err(format!("{word} is not a node attribute")),
                };
                Ok(Var::Node { node, attr })
            }
            2..=7 => {
                let id = name.expect("named");
                let link = link_of(id).ok_or_else(|| format!("unknown link {id}"))?;
                let attr = match word {
                    "TIMEOPEN" => LinkAttr::TimeOpen,
                    "TIMECLOSED" => LinkAttr::TimeClosed,
                    "FLOW" => LinkAttr::Flow,
                    "STATUS" if matches!(obj, 2..=4) => LinkAttr::Status,
                    "SETTING" if matches!(obj, 4..=7) => LinkAttr::Setting,
                    "DEPTH" if matches!(obj, 2 | 3) => LinkAttr::Depth,
                    "FULLFLOW" if matches!(obj, 2 | 3) => LinkAttr::FullFlow,
                    "FULLDEPTH" if matches!(obj, 2 | 3) => LinkAttr::FullDepth,
                    "LENGTH" if matches!(obj, 2 | 3) => LinkAttr::Length,
                    "SLOPE" if matches!(obj, 2 | 3) => LinkAttr::Slope,
                    "VELOCITY" if matches!(obj, 2 | 3) => LinkAttr::Velocity,
                    _ => {
                        return Err(format!(
                            "{word} is not an attribute of {}",
                            OBJECT_WORDS[obj]
                        ));
                    }
                };
                Ok(Var::Link { link, attr })
            }
            _ => {
                let attr = match word {
                    "TIME" => SimAttr::Time,
                    "DATE" => SimAttr::Date,
                    "CLOCKTIME" => SimAttr::ClockTime,
                    "DAY" => SimAttr::Day,
                    "MONTH" => SimAttr::Month,
                    "DAYOFYEAR" => SimAttr::DayOfYear,
                    _ => return Err(format!("{word} is not a simulation attribute")),
                };
                Ok(Var::Sim(attr))
            }
        }
    }

    /// EPA SWMM `addPremise`. The left-hand side is the first expression whose name the token
    /// starts with, else the first such named variable, else an object variable; the
    /// right-hand side a named variable, an object variable or a value (EPA SWMM's `match`
    /// ignores case and compares only the name's length).
    fn premise(
        tok: &[String],
        or: bool,
        link_of: &dyn Fn(&str) -> Option<usize>,
        node_of: &dyn Fn(&str) -> Option<NodeRef>,
        variables: &[(String, Var)],
        expressions: &[(String, Expr)],
    ) -> Result<Premise, String> {
        if tok.len() < 4 {
            return Err("too few items".into());
        }
        let named = |t: &str| {
            variables
                .iter()
                .find(|(name, _)| starts_with_word(t, name))
                .map(|&(_, v)| v)
        };
        let mut n = 1;
        let lhs = if let Some(e) = expressions
            .iter()
            .position(|(name, _)| starts_with_word(&tok[1], name))
        {
            Lhs::Expr(e)
        } else if let Some(v) = named(&tok[1]) {
            Lhs::Var(v)
        } else {
            Lhs::Var(Self::variable(tok, &mut n, link_of, node_of)?)
        };
        n += 1;
        let op = tok.get(n).ok_or("too few items")?;
        let rel = match op.as_str() {
            "=" => Rel::Eq,
            "<>" => Rel::Ne,
            "<" => Rel::Lt,
            "<=" => Rel::Le,
            ">" => Rel::Gt,
            ">=" => Rel::Ge,
            _ => return Err(format!("unknown relation {op}")),
        };
        n += 1;
        let v = tok.get(n).ok_or("too few items")?;
        let rhs = if let Some(var) = named(v) {
            Rhs::Var(var)
        } else if find_match(v, &OBJECT_WORDS).is_some() {
            Rhs::Var(Self::variable(tok, &mut n, link_of, node_of)?)
        } else {
            match lhs {
                Lhs::Var(l) => Rhs::Value(Self::premise_value(v, l)?),
                Lhs::Expr(_) => Rhs::Value(v.parse().map_err(|_| format!("bad value {v}"))?),
            }
        };
        n += 1;
        if tok
            .get(n)
            .is_some_and(|t| find_match(t, &RULE_WORDS).is_some())
        {
            return Err("another clause on the same line".into());
        }
        Ok(Premise { or, lhs, rel, rhs })
    }

    /// EPA SWMM `getPremiseValue`.
    fn premise_value(v: &str, lhs: Var) -> Result<f64, String> {
        let bad = || format!("bad value {v}");
        match lhs {
            Var::Link {
                attr: LinkAttr::Status,
                ..
            } => {
                // OFF/ON, else CLOSED/OPEN, as 0 and 1.
                find_match(v, &["OFF", "ON"])
                    .or_else(|| find_match(v, &["CLOSED", "OPEN"]))
                    .map(|i| i as f64)
                    .ok_or_else(bad)
            }
            Var::Sim(SimAttr::Time | SimAttr::ClockTime)
            | Var::Link {
                attr: LinkAttr::TimeOpen | LinkAttr::TimeClosed,
                ..
            } => str_to_time(v).ok_or_else(bad),
            #[allow(clippy::cast_precision_loss)]
            Var::Sim(SimAttr::Date) => crate::inp::date_days(v).map(|d| d as f64).ok_or_else(bad),
            Var::Sim(SimAttr::Day) => {
                let d: f64 = v.parse().map_err(|_| bad())?;
                if (1.0..=7.0).contains(&d) {
                    Ok(d)
                } else {
                    Err(bad())
                }
            }
            Var::Sim(SimAttr::Month) => {
                let d: f64 = v.parse().map_err(|_| bad())?;
                if (1.0..=12.0).contains(&d) {
                    Ok(d)
                } else {
                    Err(bad())
                }
            }
            Var::Sim(SimAttr::DayOfYear) => {
                // "MM/DD" (in a non-leap year), or a day number from 1 to 365.
                if let Some(d) = crate::inp::date_days(&format!("{v}/1947")) {
                    #[allow(clippy::cast_precision_loss)]
                    return Ok(day_of_year(d) as f64);
                }
                let d: f64 = v.parse().map_err(|_| bad())?;
                if (1.0..=365.0).contains(&d) {
                    Ok(d)
                } else {
                    Err(bad())
                }
            }
            _ => v.parse().map_err(|_| bad()),
        }
    }

    /// EPA SWMM `addAction` and `setActionSetting`. Returns the action and the index of the
    /// token after it. An orifice, weir or conduit that an action names becomes controlled.
    fn action(
        tok: &[String],
        link_of: &dyn Fn(&str) -> Option<usize>,
        controlled: &mut HashMap<usize, usize>,
        links: &mut Vec<Link>,
        cx: &Context,
    ) -> Result<(Action, usize), String> {
        if tok.len() < 6 {
            return Err("too few items".into());
        }
        // EPA SWMM acts on conduits, pumps, orifices, weirs and outlets, not on a LINK.
        let obj = find_match(&tok[1], &OBJECT_WORDS)
            .filter(|o| (3..=7).contains(o))
            .ok_or_else(|| format!("cannot act on {}", tok[1]))?;
        let id = tok[2].as_str();
        let link = link_of(id).ok_or_else(|| format!("unknown link {id}"))?;
        let attr = find_match(&tok[3], &ATTRIB_WORDS)
            .map(|a| ATTRIB_WORDS[a])
            .ok_or_else(|| format!("unknown attribute {}", tok[3]))?;
        let m = cx.model;
        let nc = m.net.conduits.len();
        let not_a = || format!("{id} is not a {}", OBJECT_WORDS[obj]);
        if let std::collections::hash_map::Entry::Vacant(e) = controlled.entry(link) {
            let gate = m
                .gates
                .iter()
                .find(|(s, _)| *s + nc == link)
                .map(|(_, g)| g.clone());
            let kind = match (obj, &gate) {
                (3, _) if link < nc => Controlled::Conduit,
                (5, Some(Gate::Orifice { .. })) => Controlled::Orifice,
                (6, Some(Gate::Weir { .. })) => Controlled::Weir,
                _ => return Err(not_a()),
            };
            // A split conduit's segments: its own id and those marked with it.
            let mark = format!("{id}{SEGMENT_MARK}");
            let segments = if kind == Controlled::Conduit {
                (0..nc)
                    .filter(|&k| m.link_ids[k] == id || m.link_ids[k].starts_with(&mark))
                    .collect()
            } else {
                Vec::new()
            };
            e.insert(links.len());
            links.push(Link {
                link,
                kind,
                gate,
                segments,
                setting: 1.0,
                target: 1.0,
                last_set: -cx.start_clock,
                switch: None,
            });
        }
        let target = controlled[&link];
        let kind = links[target].kind;
        let want = match obj {
            3 => Controlled::Conduit,
            4 => Controlled::Pump,
            5 => Controlled::Orifice,
            6 => Controlled::Weir,
            _ => Controlled::Outlet,
        };
        if want != kind {
            return Err(not_a());
        }
        let mut setting = Setting::Fixed;
        let mut value = 1.0;
        let mut next = 6;
        match (kind, attr) {
            (Controlled::Pump, "STATUS") => {
                value = find_match(&tok[5], &["OFF", "ON"])
                    .ok_or_else(|| format!("bad status {}", tok[5]))?
                    as f64;
            }
            (Controlled::Conduit, "STATUS") => {
                value = find_match(&tok[5], &["CLOSED", "OPEN"])
                    .ok_or_else(|| format!("bad status {}", tok[5]))?
                    as f64;
            }
            (Controlled::Conduit, _) => return Err(format!("{attr} cannot be set on {id}")),
            (_, "SETTING") => match find_match(&tok[5], &["CURVE", "TIMESERIES", "PID"]) {
                Some(0) => {
                    let name = tok.get(6).ok_or("too few items")?;
                    let c = cx
                        .curves
                        .get(name)
                        .ok_or_else(|| format!("unknown curve {name}"))?;
                    check_settings(kind, c, name)?;
                    setting = Setting::Curve(c.clone());
                    next = 7;
                }
                Some(1) => {
                    let name = tok.get(6).ok_or("too few items")?;
                    let s = cx
                        .series
                        .get(name)
                        .ok_or_else(|| format!("unknown time series {name}"))?;
                    check_settings(kind, s, name)?;
                    setting = Setting::Series(s.clone());
                    next = 7;
                }
                Some(_) => {
                    if tok.len() < 9 {
                        return Err("too few items".into());
                    }
                    let g = |i: usize| -> Result<f64, String> {
                        tok[i].parse().map_err(|_| format!("bad number {}", tok[i]))
                    };
                    setting = Setting::Pid {
                        kp: g(6)?,
                        ki: g(7)?,
                        kd: g(8)?,
                        e1: 0.0,
                        e2: 0.0,
                    };
                    next = 9;
                }
                None => {
                    value = tok[5]
                        .parse()
                        .map_err(|_| format!("bad number {}", tok[5]))?;
                    if kind != Controlled::Pump && !(0.0..=1.0).contains(&value) {
                        return Err(format!("bad setting {}", tok[5]));
                    }
                    if !(value.is_finite() && value >= 0.0) {
                        return Err(format!("bad setting {}", tok[5]));
                    }
                }
            },
            _ => return Err(format!("{attr} cannot be set on {id}")),
        }
        Ok((
            Action {
                target,
                value,
                setting,
            },
            next,
        ))
    }

    /// Whether any rule or pump switch is present.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.rules.is_empty() && self.links.iter().all(|l| l.switch.is_none())
    }

    /// The first rule time after `t`, s from the start, when the rules are evaluated at
    /// intervals (`RULE_STEP`): the driver ends a step there, as EPA SWMM does.
    #[must_use]
    pub fn next_rule_after(&self, t: f64) -> Option<f64> {
        if self.rule_step <= 0.0 || self.rules.is_empty() {
            return None;
        }
        let mut r = self.next_rule;
        while r <= t + 1e-3 {
            r += self.rule_step;
        }
        Some(r)
    }

    /// A variable's value in the file's units at `t` s from the start (EPA SWMM
    /// `getVariableValue`); `None` is EPA SWMM's `MISSING`.
    fn value(&self, v: Var, m: &Model, state: &State, t: f64) -> Option<f64> {
        let t = t + CLOCK_LEAD;
        let (len, flow) = if self.us_units { (FT, CFS) } else { (1.0, 1.0) };
        let clock = (self.start_clock + t) / DAY;
        #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
        let day = self.start_day + clock.floor() as i64;
        match v {
            Var::Sim(a) =>
            {
                #[allow(clippy::cast_precision_loss)]
                Some(match a {
                    SimAttr::Time => t / DAY,
                    SimAttr::Date => day as f64,
                    SimAttr::ClockTime => clock - clock.floor(),
                    SimAttr::Day => day_of_week(day) as f64,
                    SimAttr::Month => civil(day).1 as f64,
                    SimAttr::DayOfYear => day_of_year(day) as f64,
                })
            }
            Var::Node { node, attr } => {
                let (depth, head) = Self::node_state(m, state, node);
                Some(match attr {
                    NodeAttr::Depth => depth / len,
                    NodeAttr::Head => head / len,
                    NodeAttr::Inflow => match node {
                        NodeRef::Volume(i) => self.last_inflow[i] / flow,
                        NodeRef::Outfall(_) => 0.0,
                    },
                    // A storage unit's own volume, held at its full volume above its full
                    // depth (node.c, storage_getVolume); EPA SWMM's junctions and outfalls
                    // have none (node_getVolume, with a full volume of 0).
                    NodeAttr::Volume => match node {
                        NodeRef::Volume(i) => {
                            m.storage_volumes[i].as_ref().map_or(0.0, |(v, full)| {
                                v.volume(m.node_inverts[i] + depth.min(*full)) / (len * len * len)
                            })
                        }
                        NodeRef::Outfall(_) => 0.0,
                    },
                    NodeAttr::MaxDepth => match node {
                        NodeRef::Volume(i) => self.max_depth[i] / len,
                        NodeRef::Outfall(o) => self.outfall_max_depth[o] / len,
                    },
                })
            }
            Var::Link { link, attr } => {
                let c = self.links.iter().find(|l| l.link == link);
                match attr {
                    LinkAttr::Flow => Some(state.q[link] / flow),
                    // A conduit's status or a pump's setting; MISSING for other links. A
                    // conduit that no action names is always open.
                    LinkAttr::Status => match c {
                        Some(l) if matches!(l.kind, Controlled::Pump | Controlled::Conduit) => {
                            Some(l.setting)
                        }
                        Some(_) => None,
                        None => (link < m.net.conduits.len()).then_some(1.0),
                    },
                    // A pump's, orifice's or weir's setting (fully open if no action names
                    // it); MISSING for outlets and conduits, as in EPA SWMM.
                    LinkAttr::Setting => match c {
                        Some(l)
                            if matches!(
                                l.kind,
                                Controlled::Pump | Controlled::Orifice | Controlled::Weir
                            ) =>
                        {
                            Some(l.setting)
                        }
                        Some(_) => None,
                        None => {
                            let nc = m.net.conduits.len();
                            let s = link.checked_sub(nc).map(|s| &m.net.structures[s].kind);
                            matches!(
                                s,
                                Some(StructureKind::Orifice { .. } | StructureKind::Weir(_))
                            )
                            .then_some(1.0)
                        }
                    },
                    LinkAttr::TimeOpen | LinkAttr::TimeClosed => {
                        let (setting, last) =
                            c.map_or((1.0, -self.start_clock), |l| (l.setting, l.last_set));
                        let open = setting > 0.0;
                        if open != (attr == LinkAttr::TimeOpen) {
                            return None;
                        }
                        Some((t - last) / DAY)
                    }
                    LinkAttr::Depth => self.link_depth(link, m, state).map(|d| d / len),
                    // Conduits only; MISSING for other links (getVariableValue).
                    LinkAttr::FullFlow => self.conduits.get(&link).map(|g| {
                        if self.us_units {
                            g.q_full_cfs
                        } else {
                            g.q_full_cfs * CFS
                        }
                    }),
                    LinkAttr::FullDepth => {
                        self.conduits.get(&link).map(|g| g.section.depth() / len)
                    }
                    LinkAttr::Length => self.conduits.get(&link).map(|g| g.length / len),
                    LinkAttr::Slope => self.conduits.get(&link).map(|g| g.slope),
                    // link_getVelocity: the flow over the area at the conduit's depth, zero at
                    // depths up to 0.01 ft, in EPA SWMM's orientation of the conduit.
                    LinkAttr::Velocity => {
                        let g = self.conduits.get(&link)?;
                        let depth = self.link_depth(link, m, state)?;
                        if depth <= 0.01 * FT {
                            return Some(0.0);
                        }
                        let area = g.section.area(depth);
                        if area <= FUDGE_FT * FT * FT {
                            return Some(0.0);
                        }
                        Some(g.direction * state.q[link] / area / len)
                    }
                }
            }
        }
    }

    /// A node's depth and head, m.
    fn node_state(m: &Model, state: &State, node: NodeRef) -> (f64, f64) {
        match node {
            NodeRef::Volume(i) => {
                let depth = (state.eta[i] - m.node_inverts[i]).max(0.0);
                (depth, m.node_inverts[i] + depth)
            }
            NodeRef::Outfall(o) => {
                let inv = m.outfalls[o].invert;
                let depth = (m.outfall_heads()[o] - inv).max(0.0);
                (depth, inv + depth)
            }
        }
    }

    /// The depth and head at a structure's end, m: a volume's, or the outfall's at a fixed
    /// head.
    fn end_state(m: &Model, state: &State, link: usize, end: End) -> (f64, f64) {
        match end {
            End::Volume(i) => Self::node_state(m, state, NodeRef::Volume(i)),
            End::Head(h) => {
                let inv = m
                    .outfalls
                    .iter()
                    .find(|o| o.link == link && !o.via_conduit)
                    .map_or(h, |o| o.invert);
                let depth = (h - inv).max(0.0);
                (depth, inv + depth)
            }
        }
    }

    /// A link's depth, m, as EPA SWMM's `Link.newDepth` (spec 6.2): `None` for a link that
    /// is not in the file.
    fn link_depth(&self, link: usize, m: &Model, state: &State) -> Option<f64> {
        let fudge = FUDGE_FT * FT;
        if let Some(g) = self.conduits.get(&link) {
            return Some(self.conduit_depth(g, m, state, g.direction * state.q[link]));
        }
        let nc = m.net.conduits.len();
        let st = &m.net.structures[link.checked_sub(nc)?];
        let (y_a, h_a) = Self::end_state(m, state, link, st.from);
        let (y_b, h_b) = Self::end_state(m, state, link, st.to);
        let setting = self
            .links
            .iter()
            .find(|l| l.link == link)
            .map_or(1.0, |l| l.setting);
        let gate = m
            .gates
            .iter()
            .find(|(s, _)| *s + nc == link)
            .map(|(_, g)| g);
        match (&st.kind, gate) {
            // A pump's depth is never set (link.c).
            (StructureKind::Pump { .. } | StructureKind::DepthPump { .. }, _) => Some(0.0),
            // orifice_getInflow.
            (
                _,
                Some(Gate::Orifice {
                    crest,
                    section,
                    bottom,
                    ..
                }),
            ) => {
                let (h1, h2, y1) = if h_a >= h_b {
                    (h_a, h_b, y_a)
                } else {
                    (h_b, h_a, y_b)
                };
                let d = section.depth();
                let (head, f) = if *bottom {
                    let head = if h1 < *crest {
                        0.0
                    } else if h2 > *crest {
                        h1 - h2
                    } else {
                        h1 - crest
                    };
                    (head, 1.0)
                } else {
                    let crown = crest + d * setting;
                    let mid = 0.5 * (crest + crown);
                    let f = if h1 < crown && crown > *crest {
                        (h1 - crest) / (crown - crest)
                    } else {
                        1.0
                    };
                    let head = if f < 1.0 {
                        h1 - crest
                    } else if h2 < mid {
                        h1 - mid
                    } else {
                        h1 - h2
                    };
                    (head, f)
                };
                if head <= fudge || y1 <= fudge {
                    Some(0.0)
                } else {
                    Some(d * setting * f)
                }
            }
            // weir_getInflow.
            (_, Some(Gate::Weir { full, .. })) => {
                let h1 = if h_a > h_b { h_a } else { h_b };
                let crest = full.crest + (1.0 - setting) * full.height;
                let crown = full.crest + full.height;
                if h1 - crest <= fudge || crest >= crown {
                    Some(0.0)
                } else if h1 >= crown && full.surcharge {
                    Some(crown - crest)
                } else {
                    Some((h1 - crest).min(full.height))
                }
            }
            // outlet_getInflow.
            (StructureKind::Rating(r), _) => {
                let forward = h_a >= h_b;
                let (h1, h2, y1) = if forward {
                    (h_a, h_b, y_a)
                } else {
                    (h_b, h_a, y_b)
                };
                let head = if r.head {
                    h1 - h2.max(r.crest)
                } else {
                    h1 - r.crest
                };
                if head <= fudge || y1 <= fudge || (r.gated && !forward) {
                    Some(0.0)
                } else {
                    Some(head)
                }
            }
            _ => None,
        }
    }

    /// A conduit's depth, m, as EPA SWMM's dynamic wave leaves it (dwflow.c,
    /// `dwflow_findConduitFlow`, `getFlowClass`, `findSurfArea`): the mean of its end depths,
    /// at most its full depth, where an end that falls freely is at the lesser of critical
    /// and normal depth and a dry end at `FUDGE`. `q` is its flow in EPA SWMM's orientation.
    fn conduit_depth(&self, g: &ConduitGeom, m: &Model, state: &State, q: f64) -> f64 {
        let fudge = FUDGE_FT * FT;
        let full = g.section.depth();
        let (d1, h1) = Self::node_state(m, state, g.n1);
        let (d2, h2) = Self::node_state(m, state, g.n2);
        let (z1, z2) = (g.inv1 + g.off1, g.inv2 + g.off2);
        let (h1, h2) = (h1.max(z1), h2.max(z2));
        let cap = |y: f64| if self.slot { y } else { y.min(full) };
        let mut y1 = cap((h1 - z1).max(fudge));
        let mut y2 = cap((h2 - z2).max(fudge));
        // Offsets above an outfall's water count from its surface.
        let off1 = match g.n1 {
            NodeRef::Outfall(_) => (g.off1 - d1).max(0.0),
            NodeRef::Volume(_) => g.off1,
        };
        let off2 = match g.n2 {
            NodeRef::Outfall(_) => (g.off2 - d2).max(0.0),
            NodeRef::Volume(_) => g.off2,
        };
        let qa = q.abs();
        let fall = || {
            let yc = critical_depth(&g.section, qa, self.g).min(full);
            let yn = normal_depth(&g.section, g.n, g.slope, qa);
            (if yn < yc { yn } else { yc }).max(fudge)
        };
        let both_full = y1 >= full && y2 >= full;
        if !both_full {
            if y1 > fudge && y2 > fudge {
                if q < 0.0 {
                    if off1 > 0.0 && y1 < fall_min(&g.section, g, qa, self.g) {
                        y1 = fall();
                    }
                } else if off2 > 0.0 && y2 < fall_min(&g.section, g, qa, self.g) {
                    y2 = fall();
                }
            } else if y1 <= fudge && y2 <= fudge {
                // Dry: both ends at FUDGE.
            } else if y2 > fudge {
                if h2 < z1 {
                    y1 = fudge;
                } else if off1 > 0.0 {
                    y1 = fall();
                }
            } else if h1 < z2 {
                y2 = fudge;
            } else if off2 > 0.0 {
                y2 = fall();
            }
        }
        (0.5 * (y1 + y2)).min(full)
    }

    /// EPA SWMM `compareValues`, which also records the two sides.
    fn compare_values(&mut self, l: f64, rel: Rel, r: f64) -> bool {
        self.set_point = r;
        self.control_value = l;
        match rel {
            Rel::Eq => l == r,
            Rel::Ne => l != r,
            Rel::Lt => l < r,
            Rel::Le => l <= r,
            Rel::Gt => l > r,
            Rel::Ge => l >= r,
        }
    }

    /// EPA SWMM `compareTimes`: equality within half a step.
    fn compare_times(&mut self, l: f64, rel: Rel, r: f64, half: f64) -> bool {
        match rel {
            Rel::Eq => l >= r - half && l < r + half,
            Rel::Ne => l < r - half || l >= r + half,
            _ => self.compare_values(l, rel, r),
        }
    }

    /// EPA SWMM `evaluatePremise`.
    fn premise_true(&mut self, p: &Premise, m: &Model, state: &State, t: f64, dt: f64) -> bool {
        let l = match p.lhs {
            Lhs::Var(v) => match self.value(v, m, state, t) {
                Some(l) => l,
                None => return false,
            },
            // mathexpr_eval, with a missing variable's value MISSING.
            Lhs::Expr(e) => {
                let var = |i: usize| {
                    self.value(self.variables[i].1, m, state, t)
                        .unwrap_or(MISSING)
                };
                let l = self.expressions[e].1.eval(&var);
                if l == MISSING {
                    return false;
                }
                l
            }
        };
        let r = match p.rhs {
            Rhs::Value(v) => v,
            Rhs::Var(v) => match self.value(v, m, state, t) {
                Some(r) => r,
                None => return false,
            },
        };
        let half = dt / DAY / 2.0;
        match p.lhs {
            Lhs::Var(Var::Sim(SimAttr::Time | SimAttr::ClockTime)) => {
                self.compare_times(l, p.rel, r, half)
            }
            Lhs::Var(Var::Link {
                attr: LinkAttr::TimeOpen | LinkAttr::TimeClosed,
                ..
            }) => {
                let res = self.compare_times(l, p.rel, r, half);
                self.control_value = l * 24.0;
                res
            }
            _ => self.compare_values(l, p.rel, r),
        }
    }

    /// EPA SWMM `updateActionValue` for action `k` of rule `r`.
    fn update_value(&mut self, r: usize, then: bool, k: usize, t: f64, dt: f64) {
        let cv = self.control_value;
        let sp = self.set_point;
        let target = {
            let a = self.action_ref(r, then, k);
            self.links[a.target].target
        };
        let is_pump = {
            let a = self.action_ref(r, then, k);
            self.links[a.target].kind == Controlled::Pump
        };
        let a = self.action_mut(r, then, k);
        match &mut a.setting {
            Setting::Fixed => {}
            Setting::Curve(c) => a.value = table_lookup(c, cv),
            Setting::Series(s) => a.value = table_lookup(s, t + CLOCK_LEAD),
            Setting::Pid { kp, ki, kd, e1, e2 } => {
                // EPA SWMM getPIDSetting, with the step in minutes.
                let dtm = dt / 60.0;
                let tol = 1e-4;
                let mut e0 = sp - cv;
                if e0.abs() > 1e-6 {
                    e0 = if sp != 0.0 { e0 / sp } else { e0 / cv };
                }
                if (e0 - *e1).abs() < tol {
                    *e2 = 0.0;
                    *e1 = 0.0;
                }
                let p = e0 - *e1;
                let i = if *ki == 0.0 { 0.0 } else { e0 * dtm / *ki };
                let d = *kd * (e0 - 2.0 * *e1 + *e2) / dtm;
                let mut update = *kp * (p + i + d);
                if update.abs() < tol {
                    update = 0.0;
                }
                let mut setting = target + update;
                *e2 = *e1;
                *e1 = e0;
                if setting < 0.0 {
                    setting = 0.0;
                }
                if !is_pump && setting > 1.0 {
                    setting = 1.0;
                }
                a.value = setting;
            }
        }
    }

    fn action_ref(&self, r: usize, then: bool, k: usize) -> &Action {
        let rule = &self.rules[r];
        if then {
            &rule.then[k]
        } else {
            &rule.otherwise[k]
        }
    }

    fn action_mut(&mut self, r: usize, then: bool, k: usize) -> &mut Action {
        let rule = &mut self.rules[r];
        if then {
            &mut rule.then[k]
        } else {
            &mut rule.otherwise[k]
        }
    }

    /// Sets a controlled link's setting in the network.
    fn write(l: &Link, m: &mut Model, nc: usize) {
        if l.kind == Controlled::Conduit {
            for &k in &l.segments {
                m.net.conduits[k].closed = l.setting == 0.0;
            }
            return;
        }
        let kind = &mut m.net.structures[l.link - nc].kind;
        match (kind, &l.gate) {
            (k, Some(g)) => *k = g.kind(l.setting),
            (StructureKind::Pump { setting, .. } | StructureKind::DepthPump { setting, .. }, _) => {
                *setting = l.setting;
            }
            (StructureKind::Rating(r), _) => r.setting = l.setting,
            _ => unreachable!("controlled links are pumps, outlets, orifices, weirs, conduits"),
        }
    }

    /// Applies the pump switches and the rules at `t` s from the start, before a step of `dt`
    /// s from the state `state`, and sets the network's pumps and outlets (EPA SWMM
    /// `evaluateControlRules`). `inflow` is each node's external inflow at `t`, m³/s.
    pub fn apply(&mut self, m: &mut Model, state: &State, t: f64, dt: f64, inflow: &[f64]) {
        // Pump startup and shutoff depths (link_setTargetSetting). Only a pump's target is
        // reset: an orifice keeps moving towards its target between rule evaluations.
        for l in self.links.iter_mut().filter(|l| l.kind == Controlled::Pump) {
            l.target = l.setting;
            if let Some((on, off, inlet, invert)) = l.switch {
                let depth = state.eta[inlet] - invert;
                if off > 0.0 && l.setting > 0.0 && depth < off {
                    l.target = 0.0;
                }
                if on > 0.0 && l.setting == 0.0 && depth > on {
                    l.target = 1.0;
                }
            }
        }
        // The rules, at every step or at each rule time.
        let due = self.rule_step == 0.0 || (t - self.next_rule).abs() < 1e-3;
        if due && !self.rules.is_empty() {
            // The chosen action for each controlled link, with its rule's priority.
            let mut chosen: Vec<Option<(usize, bool, usize)>> = vec![None; self.links.len()];
            for r in 0..self.rules.len() {
                let mut result = true;
                for k in 0..self.rules[r].premises.len() {
                    let p = self.rules[r].premises[k].clone();
                    if p.or {
                        if !result {
                            result = self.premise_true(&p, m, state, t, dt);
                        }
                    } else {
                        if !result {
                            break;
                        }
                        result = self.premise_true(&p, m, state, t, dt);
                    }
                }
                // EPA SWMM keeps a rule's actions in reverse order of the file.
                let n = if result {
                    self.rules[r].then.len()
                } else {
                    self.rules[r].otherwise.len()
                };
                for k in (0..n).rev() {
                    self.update_value(r, result, k, t, dt);
                    let target = self.action_ref(r, result, k).target;
                    let priority = self.rules[r].priority;
                    match chosen[target] {
                        Some((r0, ..)) if priority <= self.rules[r0].priority => {}
                        _ => chosen[target] = Some((r, result, k)),
                    }
                }
            }
            for (i, c) in chosen.iter().enumerate() {
                if let Some(&(r, then, k)) = c.as_ref() {
                    self.links[i].target = self.action_ref(r, then, k).value;
                }
            }
        }
        if self.rule_step > 0.0 && t + dt >= self.next_rule + self.rule_step - 1e-3 {
            self.next_rule += self.rule_step;
        }
        // Each changed setting (routing.c, evaluateControlRules; link.c, link_setSetting and
        // orifice_setSetting): an orifice with an opening time moves `Δt / rate` a step towards
        // its target, and reaches it within 0.001.
        let nc = m.net.conduits.len();
        for l in &mut self.links {
            if l.target == l.setting {
                continue;
            }
            if l.target * l.setting == 0.0 {
                l.last_set = t + CLOCK_LEAD;
            }
            let rate = l.gate.as_ref().map_or(0.0, Gate::rate);
            if rate == 0.0 || dt == 0.0 {
                l.setting = l.target;
            } else {
                let delta = l.target - l.setting;
                let step = dt / rate;
                if step + 0.001 >= delta.abs() {
                    l.setting = l.target;
                } else {
                    l.setting += step.copysign(delta);
                }
            }
            Self::write(l, m, nc);
        }
        let nv = self.last_inflow.len();
        self.last_inflow.copy_from_slice(&inflow[..nv]);
    }
}

/// A curve or time series that sets a link refused unless every value it can give is a
/// setting Inundate's links take: at least 0, and at most 1 except for a pump. EPA SWMM
/// passes any value through (`updateActionValue`); Inundate refuses the deck when it is
/// read, as it does a fixed setting outside these bounds, not part way through a run.
fn check_settings(kind: Controlled, t: &[(f64, f64)], name: &str) -> Result<(), String> {
    let top = if kind == Controlled::Pump {
        f64::INFINITY
    } else {
        1.0
    };
    if t.iter()
        .all(|&(_, y)| y.is_finite() && (0.0..=top).contains(&y))
    {
        Ok(())
    } else {
        Err(format!("{name} gives settings outside 0 to {top}"))
    }
}

/// EPA SWMM `table_lookup`: linear between points, held at the ends. The interpolated
/// value is kept between the two points' values, which exact arithmetic does and rounding
/// may not by an ulp: a setting of 1 + 2e-16 from a curve that ends at 1 would be refused
/// by the hydraulics, where EPA SWMM's would give a flow larger by that ulp.
fn table_lookup(t: &[(f64, f64)], x: f64) -> f64 {
    let (first, last) = (t[0], t[t.len() - 1]);
    if x <= first.0 {
        return first.1;
    }
    for w in t.windows(2) {
        if x <= w[1].0 {
            let (x1, y1) = w[0];
            let (x2, y2) = w[1];
            let dx = x2 - x1;
            if dx.abs() < 1e-20 {
                return (y1 + y2) / 2.0;
            }
            return (y1 + (x - x1) * (y2 - y1) / dx).clamp(y1.min(y2), y1.max(y2));
        }
    }
    last.1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calendar() {
        let d = crate::inp::date_days("3/1/2024").expect("date");
        assert_eq!(civil(d), (2024, 3, 1));
        let d = crate::inp::date_days("12/31/2023").expect("date");
        assert_eq!(civil(d), (2023, 12, 31));
        assert_eq!(day_of_year(d), 365);
        let d = crate::inp::date_days("2/29/2024").expect("date");
        assert_eq!(civil(d), (2024, 2, 29));
        assert_eq!(day_of_year(d), 60);
        // 9 December 2026 is a Wednesday (4); 1 January 2002 a Tuesday (3).
        assert_eq!(
            day_of_week(crate::inp::date_days("12/9/2026").expect("date")),
            4
        );
        assert_eq!(
            day_of_week(crate::inp::date_days("1/1/2002").expect("date")),
            3
        );
        for day in 700_000..740_000 {
            let (y, mo, da) = civil(day);
            assert_eq!(crate::inp::date_days(&format!("{mo}/{da}/{y}")), Some(day));
        }
    }

    #[test]
    fn times_and_keywords() {
        assert_eq!(str_to_time("12"), Some(0.5));
        assert_eq!(str_to_time("6:00"), Some(0.25));
        assert_eq!(str_to_time("1:30:00"), Some(1.5 / 24.0));
        assert_eq!(find_match("timeopen", &ATTRIB_WORDS), Some(13));
        assert_eq!(find_match("TIME", &ATTRIB_WORDS), Some(15));
        assert_eq!(find_match("FULLFLOW", &ATTRIB_WORDS), Some(6));
        assert_eq!(table_lookup(&[(0.0, 1.0), (2.0, 3.0)], 1.0), 2.0);
        assert_eq!(table_lookup(&[(0.0, 1.0), (2.0, 3.0)], 5.0), 3.0);
    }

    /// The test deck with its rules replaced by `rules`.
    fn deck(rules: &str) -> String {
        let text = include_str!("../tests/swmm/controls.inp");
        let a = text.find("[CONTROLS]").expect("controls");
        let b = text.find("[TIMESERIES]").expect("series");
        format!("{}[CONTROLS]\n{rules}\n{}", &text[..a], &text[b..])
    }

    fn setting(im: &crate::inp::InpModel, id: &str) -> f64 {
        let m = &im.model;
        let j = m.link_ids.iter().position(|l| l == id).expect("link");
        match &m.net.structures[j - m.net.conduits.len()].kind {
            StructureKind::Pump { setting, .. } | StructureKind::DepthPump { setting, .. } => {
                *setting
            }
            StructureKind::Rating(r) => r.setting,
            k => panic!("{k:?}"),
        }
    }

    /// Applies the rules once at `t` with every well `depth_ft` deep.
    fn run(rules: &str, t: f64, depth_ft: f64) -> crate::inp::InpModel {
        let mut im = crate::inp::parse_inp(&deck(rules), None).expect("parses");
        let mut state = im.model.initial_state();
        for (e, z) in state.eta.iter_mut().zip(&im.model.node_inverts) {
            *e = z + depth_ft * FT;
        }
        let inflow = vec![0.0; state.eta.len()];
        let mut c = im.controls.clone();
        c.apply(&mut im.model, &state, t, 5.0, &inflow);
        im.controls = c;
        im
    }

    /// EPA SWMM's own evaluation order (controls.c, controls_evaluate): premises left to right,
    /// an AND that finds the result false ends the rule; within a rule the last action on a
    /// link wins; across rules the first, unless a later one has a higher priority.
    #[test]
    fn rules_evaluate_as_epa_swmm_does() {
        // A AND B OR C with A false: false, even though C is true.
        let im = run(
            "RULE A\nIF SIMULATION TIME > 1\nAND NODE W1 DEPTH > 0\nOR SIMULATION TIME < 1\n\
THEN PUMP P1 STATUS = ON\nELSE PUMP P1 SETTING = 0.25",
            0.0,
            1.0,
        );
        assert_eq!(setting(&im, "P1"), 0.25);
        // A OR B AND C: (A or B) and C.
        let im = run(
            "RULE A\nIF SIMULATION TIME > 1\nOR NODE W1 DEPTH > 0.5\nAND NODE W1 HEAD > 100.9\n\
THEN PUMP P1 STATUS = ON",
            0.0,
            1.0,
        );
        assert_eq!(setting(&im, "P1"), 1.0);
        // Two actions on one link in one rule: the last one written.
        let im = run(
            "RULE A\nIF NODE W2 DEPTH > 0\nTHEN PUMP P2 SETTING = 0.3\nAND PUMP P2 SETTING = 0.7",
            0.0,
            1.0,
        );
        assert_eq!(setting(&im, "P2"), 0.7);
        // Equal priorities: the first rule. A higher priority later: the later rule.
        let two = |p: &str| {
            format!(
                "RULE A\nIF NODE W2 DEPTH > 0\nTHEN PUMP P2 SETTING = 0.3\nPRIORITY 1\n\
RULE B\nIF NODE W2 DEPTH > 0\nTHEN PUMP P2 SETTING = 0.6\nPRIORITY {p}"
            )
        };
        assert_eq!(setting(&run(&two("1"), 0.0, 1.0), "P2"), 0.3);
        assert_eq!(setting(&run(&two("2"), 0.0, 1.0), "P2"), 0.6);
        // An outlet's setting premise is MISSING in EPA SWMM, so never true.
        let im = run(
            "RULE A\nIF OUTLET R3 SETTING >= 0\nTHEN OUTLET R4 SETTING = 0.5\nELSE OUTLET R4 SETTING = 0.2",
            0.0,
            1.0,
        );
        assert_eq!(setting(&im, "R4"), 0.2);
        // A control curve of the last comparison's left-hand side (W3's depth, 3 ft: 0.6).
        let im = run(
            "RULE A\nIF NODE W3 DEPTH > 0\nTHEN OUTLET R3 SETTING = CURVE SC",
            0.0,
            3.0,
        );
        assert!((setting(&im, "R3") - 0.6).abs() < 1e-12);
        // Clock times compare within half a step (2.5 s here).
        let at = |t: f64| {
            setting(
                &run(
                    "RULE A\nIF SIMULATION CLOCKTIME = 1:00\nTHEN PUMP P1 STATUS = ON",
                    t,
                    1.0,
                ),
                "P1",
            )
        };
        assert_eq!(
            (at(3597.0), at(3598.0), at(3602.4), at(3602.5)),
            (0.0, 1.0, 1.0, 0.0)
        );
        // A link open since the start has been open since midnight of the start date.
        let im = run(
            "RULE A\nIF PUMP P2 TIMEOPEN >= 0:00:10\nTHEN PUMP P2 SETTING = 0.4",
            10.0,
            1.0,
        );
        assert_eq!(setting(&im, "P2"), 0.4);
        // Weekday and month of 1 January 2002 (a Tuesday) and the date itself.
        let im = run(
            "RULE A\nIF SIMULATION DAY = 3\nAND SIMULATION MONTH = 1\nAND SIMULATION DATE = 01/01/2002\n\
AND SIMULATION DAYOFYEAR = 1\nTHEN PUMP P1 STATUS = ON",
            0.0,
            1.0,
        );
        assert_eq!(setting(&im, "P1"), 1.0);
        // A premise names the first expression whose name its word starts with (controls.c,
        // `getExpressionIndex`, `match`): EXTRA is E, 0.5.
        let im = run(
            "EXPRESSION E = 0.5\nRULE A\nIF EXTRA > 0.4\nTHEN OUTLET R3 SETTING = 0.7",
            0.0,
            1.0,
        );
        assert_eq!(setting(&im, "R3"), 0.7);
        // A pump's setting from a curve may exceed 1.
        let im = run(
            "RULE A\nIF NODE W3 DEPTH > 0\nTHEN PUMP P1 SETTING = CURVE PC3",
            0.0,
            3.0,
        );
        assert_eq!(setting(&im, "P1"), 30.0);
    }

    /// What EPA SWMM refuses, and what Inundate does not read yet, is refused by name.
    #[test]
    fn refuses_rules_it_cannot_follow() {
        for (rules, says) in [
            ("RULE A\nTHEN PUMP P1 STATUS = ON", "out of order"),
            ("RULE A\nIF NODE W1 DEPTH > 1\nPRIORITY 2", "out of order"),
            (
                "RULE A\nIF NODE X DEPTH > 1\nTHEN PUMP P1 STATUS = ON",
                "unknown node",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN OUTLET R3 SETTING = 1.5",
                "bad setting",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN PUMP R3 STATUS = ON",
                "not a PUMP",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN OUTLET R3 SETTING = CURVE NONE",
                "unknown curve",
            ),
            // Settings outside what Inundate's links take are refused when read, not when
            // a run reaches them.
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN OUTLET R3 SETTING = CURVE PC3",
                "PC3 gives settings outside 0 to 1",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN OUTLET R4 SETTING = TIMESERIES HYD",
                "HYD gives settings outside 0 to 1",
            ),
            // EPA SWMM acts on conduits, pumps, orifices, weirs and outlets, not on a LINK.
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN LINK P1 STATUS = ON",
                "cannot act on LINK",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN WEIR P1 SETTING = 0.5",
                "not a WEIR",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN CONDUIT R3 STATUS = CLOSED",
                "not a CONDUIT",
            ),
            (
                "RULE A\nIF GAGE G1 INTENSITY > 1\nTHEN PUMP P1 STATUS = ON",
                "rain gage",
            ),
            // EPA SWMM refuses a variable named after an attribute, a variable or expression
            // used before it is defined, and a malformed expression.
            ("VARIABLE Depth = NODE W1 DEPTH", "named after an attribute"),
            ("VARIABLE D1 = NODE W1", "too few items"),
            ("EXPRESSION E = D1 + 1", "math expression"),
            (
                "VARIABLE D1 = NODE W1 DEPTH\nEXPRESSION E = (D1)-1",
                "math expression",
            ),
            (
                "RULE A\nIF E1 > 1\nTHEN PUMP P1 STATUS = ON\nEXPRESSION E1 = 2",
                "unknown object",
            ),
            (
                "RULE A\nIF PUMP P1 DEPTH > 1\nTHEN PUMP P1 STATUS = ON",
                "not an attribute of PUMP",
            ),
            (
                "RULE A\nIF NODE W1 DEPTH > 1\nTHEN PUMP P1 STATUS = ON\nRULE A",
                "duplicate",
            ),
        ] {
            let e = crate::inp::parse_inp(&deck(rules), None).expect_err(rules);
            assert!(e.to_string().contains(says), "{rules}: {e}");
        }
    }

    /// With RULE_STEP the rules are evaluated at its multiples only, and steps end there.
    #[test]
    fn rule_step() {
        let text = deck("RULE A\nIF SIMULATION TIME > 0\nTHEN PUMP P1 STATUS = ON")
            .replace("ROUTING_STEP 5", "ROUTING_STEP 5\nRULE_STEP 00:01:00");
        let im = crate::inp::parse_inp(&text, None).expect("parses");
        assert_eq!(im.controls.rule_step, 60.0);
        assert_eq!(im.controls.next_rule_after(0.0), Some(60.0));
        assert_eq!(im.controls.next_rule_after(59.0), Some(60.0));
        assert_eq!(im.controls.next_rule_after(60.0), Some(120.0));
    }
}
