/*!
    The registry's units read by machine, as `record_units` reads a record's unit written without words
    (research/CODEBASE_RULES_PLAN.md, T2): registry/physics/units.json's symbols, their prefixes and its counted nouns,
    a product by a space, a quotient by a slash, a power by a caret, a group in parentheses, a square root by
    `sqrt(...)`, a number a factor -- each unit read to its powers of the SI's seven base units and its factor to them,
    a temperature counted from another zero to its offset. Every symbol and every number it takes is a line of the table
    it is given: the build's, read from units.json (build/typed.rs), and the crate's, `quantity::UNITS`, which the build
    writes from the same lines. A unit said in words ("onsets a second a part"), a quantity's own unit (`$name`) and a
    part's unit by its path are read by src/record_units.rs. */

/// A symbol of units.json -- a unit or a counted noun -- with its powers of the bases and its factor to them.
#[derive(Clone, Copy, Debug)]
pub struct Symbol<'a> {
    pub name: &'a str,
    pub powers: &'a [f64],
    pub factor: f64,
    pub logarithmic: bool,
    pub prefixed: bool,
    pub count: bool,
}

/// A prefix of units.json and its factor.
#[derive(Clone, Copy, Debug)]
pub struct Prefix<'a> {
    pub name: &'a str,
    pub factor: f64,
}

/// A unit counted from another zero (the degree Celsius): its powers, its factor and its offset to the base units.
#[derive(Clone, Copy, Debug)]
pub struct Offset<'a> {
    pub name: &'a str,
    pub powers: &'a [f64],
    pub factor: f64,
    pub offset: f64,
}

/**
    A table of units: units.json's bases in its order, its symbols and counted nouns, its prefixes, its units counted
    from another zero, and the definitions a reading takes from its `definitions`: zero, one, and the power a square
    root raises to. */
#[derive(Clone, Copy, Debug)]
pub struct Units<'a> {
    pub bases: &'a [&'a str],
    pub symbols: &'a [Symbol<'a>],
    pub prefixes: &'a [Prefix<'a>],
    pub offsets: &'a [Offset<'a>],
    pub zero: f64,
    pub one: f64,
    pub root: f64,
}

/**
    A unit read: its powers of the bases; its factor to them, by which a value in the unit is the value in the base
    units; its offset where it is counted from another zero; its logarithmic symbols, where a value is compared in its
    own unit and never multiplied; and whether it is a counted noun alone. */
#[derive(Clone, Debug, PartialEq)]
pub struct Reading<'a> {
    pub powers: Vec<f64>,
    pub factor: f64,
    pub offset: Option<f64>,
    pub logarithmic: Vec<&'a str>,
    pub count: bool,
}

type Tokens<'t, 'u> = core::iter::Peekable<core::slice::Iter<'t, &'u str>>;

impl<'a> Units<'a> {
    /// A unit read whole, as `record_units`'s reading_of reads one written without words: None where the table does not hold it.
    pub fn read(&self, unit: &str) -> Option<Reading<'a>> {
        let said = unit.trim();
        if let Some(offset) = self.offsets.iter().find(|offset| offset.name == said) {
            return Some(Reading { powers: offset.powers.to_vec(), factor: offset.factor, offset: Some(offset.offset), logarithmic: vec![], count: false });
        }
        let tokens = tokens(said)?;
        let mut at = tokens.iter().peekable();
        let reading = self.quotient(&mut at)?;
        let count = self.symbols.iter().any(|symbol| symbol.count && symbol.name == said);
        at.next().is_none().then_some(Reading { count, ..reading })
    }

    fn quotient(&self, at: &mut Tokens<'_, '_>) -> Option<Reading<'a>> {
        let mut reading = self.product(at)?;
        while at.next_if(|token| **token == "/").is_some() {
            reading = reading.over(self.product(at)?);
        }
        Some(reading)
    }

    fn product(&self, at: &mut Tokens<'_, '_>) -> Option<Reading<'a>> {
        let mut reading = self.factor(at)?;
        while at.peek().is_some_and(|token| **token != ")" && **token != "/") {
            reading = reading.times(self.factor(at)?);
        }
        Some(reading)
    }

    fn factor(&self, at: &mut Tokens<'_, '_>) -> Option<Reading<'a>> {
        let token = *at.next()?;
        let reading = if token == "(" {
            let inner = self.quotient(at)?;
            at.next_if(|token| **token == ")")?;
            inner
        } else if token == "sqrt" && at.next_if(|token| **token == "(").is_some() {
            let inner = self.quotient(at)?;
            at.next_if(|token| **token == ")")?;
            inner.raised(self.root)
        } else if token.starts_with(|c: char| c.is_ascii_digit()) {
            self.number(token.parse().ok()?)
        } else {
            self.symbol(token)?
        };
        if at.next_if(|token| **token == "^").is_none() {
            return Some(reading);
        }
        let minus = at.next_if(|token| **token == "-").is_some();
        let power = at.next()?.parse::<f64>().ok().filter(|power| power.is_finite())?;
        Some(reading.raised(if minus { -power } else { power }))
    }

    fn number(&self, factor: f64) -> Reading<'a> {
        Reading { powers: vec![self.zero; self.bases.len()], factor, offset: None, logarithmic: vec![], count: false }
    }

    fn symbol(&self, word: &str) -> Option<Reading<'a>> {
        let symbols = self.symbols;
        let named = |name: &str| symbols.iter().find(|symbol| symbol.name == name);
        let (symbol, factor) = match named(word) {
            Some(symbol) => (symbol, symbol.factor),
            None => self.prefixes.iter().find_map(|prefix| {
                let symbol = named(word.strip_prefix(prefix.name)?).filter(|symbol| symbol.prefixed)?;
                Some((symbol, prefix.factor * symbol.factor))
            })?,
        };
        let logarithmic = if symbol.logarithmic { vec![symbol.name] } else { vec![] };
        Some(Reading { powers: symbol.powers.to_vec(), factor, offset: None, logarithmic, count: false })
    }
}

impl<'a> Reading<'a> {
    /// A value in the unit, in the SI's base units: None where the unit is logarithmic, its value compared in its own unit.
    pub fn in_si(&self, value: f64) -> Option<f64> {
        self.logarithmic.is_empty().then(|| match self.offset {
            Some(offset) => value * self.factor + offset,
            None => value * self.factor,
        })
    }

    fn times(mut self, other: Reading<'a>) -> Reading<'a> {
        self.powers.iter_mut().zip(&other.powers).for_each(|(power, more)| *power += more);
        self.factor *= other.factor;
        self.logarithmic.extend(other.logarithmic);
        self
    }

    fn over(mut self, other: Reading<'a>) -> Reading<'a> {
        self.powers.iter_mut().zip(&other.powers).for_each(|(power, less)| *power -= less);
        self.factor /= other.factor;
        self.logarithmic.extend(other.logarithmic);
        self
    }

    fn raised(mut self, power: f64) -> Reading<'a> {
        self.powers.iter_mut().for_each(|each| *each *= power);
        self.factor = self.factor.powf(power);
        self
    }
}

/// A unit's tokens: words, numbers, `/ ^ ( ) -`; None where anything else is written.
fn tokens(unit: &str) -> Option<Vec<&str>> {
    let mut out = vec![];
    let mut rest = unit.trim_start();
    while let Some(first) = rest.chars().next() {
        let length = if letter(first) {
            rest.find(|c: char| !letter(c)).unwrap_or(rest.len())
        } else if first.is_ascii_digit() {
            number_length(rest)
        } else if "/^()-".contains(first) {
            first.len_utf8()
        } else {
            return None;
        };
        let (token, after) = rest.split_at(length);
        out.push(token);
        rest = after.trim_start();
    }
    Some(out)
}

fn letter(c: char) -> bool {
    c.is_ascii_alphabetic() || c == '°' || c == '%'
}

fn digits(text: &str) -> usize {
    text.find(|c: char| !c.is_ascii_digit()).unwrap_or(text.len())
}

/// A number's length at the head of a text: its digits, and a point and more digits where they follow.
fn number_length(text: &str) -> usize {
    let whole = digits(text);
    match text[whole..].strip_prefix('.') {
        Some(fraction) if fraction.starts_with(|c: char| c.is_ascii_digit()) => whole + '.'.len_utf8() + digits(fraction),
        _ => whole,
    }
}
