/*!
    Where a recorded speaker's resonances are heading in each voiced sound, and when they go from one to the next: what
    vtl-speech `resonances` writes in languages/resonances.json (research/VOCALWIND_LANGUAGES.md, "English").

    What is read about a sound's middle is where a tongue on its way through it was, short of where it was going by as much
    as the sound is short. A body whose shapes sound so, and whose own movements then fall short of them in their turn, says
    every vowel nearer the middle of the mouth than people do, and a diphthong hardly at all. So the movement is taken out of
    what was read. A sentence is a row of commands, one a sound, which its resonances (their logarithms) follow by the
    reader's own approach to a target, of the fifth order (src/v24/gestural.rs `shares`), each left where the next begins as
    the tract leaves it: a slow approach is begun early, and one found as if the two went on at once would leave the sound
    before it no time when it is performed. That is linear in what is commanded, so that the commands are the least squares'
    over every frame read in a vowel, a glide or a lateral. A diphthong is two, the
    second from some share of its length on; a consonant without resonances of its own to read is two as well, one by the
    voiced sound before it and one by that after it, as its loci are. A frame far from what the commands make of it weighs
    little: linear prediction takes one resonance for another now and then.

    How fast the approach is, how long after a sound's beginning it is half way there, and each diphthong's share are those
    that leave least of what was read over: first for all sounds alike, then for each its own. One pace for all has the
    sounds gone to quickly come from afar: a recorded man's [i:] a seventh of a second long and longer stands level at 2,440
    Hz in its second resonance and his [j] of any length at 2,330, where it heads for 2,680 in both. Nor does a single sound
    head past where its speaker is heard to go in it: it is held within the middle of what was read where the voice had come
    furthest to it, and the others are solved about it. A later second part heading further looks much like an earlier one heading less
    far; so of a diphthong's shares only those are taken by which its end lies nowhere past the speaker's own single sounds.

    The first resonance of a glide or a lateral is its passage's, and leaps as the passage opens: of a recorded man's [l]s
    between a consonant and a vowel from 353 Hz about their middles to 442 in their last fifth and 545 as they end, where
    their second stays within 100. The voice has by the commands come furthest to such a sound just there. Its first
    resonance lies under its neighbours', so that one read about its middle is never lower than where it heads: it is held
    to no higher than the middle of those.

    And a vowel said without stress is a sound of its own. The [ʌ] of "of", "but" and "from" is half a schwa, and there are more of them than of
    "one" and "up": taken together, a recorded woman's [ʌ] was found heading for 577 and 1,836 Hz, where her stressed ones stand at 716 and 1,641
    in their middles and after [w] at 830 and 1,554, and a voice that went there said "wind" for "one". So each has its own command, and what is
    written is where the stressed one heads; of a vowel hardly ever stressed, all of them together. */
use crate::environment::{anywhere, stressed};
use crate::inventory::{phone, Kind, Manner};
use crate::gestural::{Target, MIN_GESTURE_DURATION_S};
use crate::parting::HALF_WAY_TAUS;
use crate::resonances::{ends, Moves, Pace, Sounds, Spoken, Three};
use crate::cholesky::{cholesky_factor, cholesky_solved};
use crate::v24::gestural::{shares, VALUE};
use std::collections::BTreeMap;
use musebots_registry::arithmetic::{HALF, PAIR, SIX, TRIPLE};

/// A sentence as it was heard: when each of its sounds begins (s) and its phone ("" a pause), and each frame read in a voiced one: when (s), which of them, and its first three resonances (Hz).
#[derive(Clone, Debug, Default)]
pub struct Heard {
    pub sounds: Vec<(f64, String)>,
    pub frames: Vec<(f64, usize, Three)>,
}

/// The time constants tried (s), and how long after a sound's beginning its resonances are half way to it (s).
const TAUS_S: [f64; 6] = [0.012, 0.014, 0.016, 0.018, 0.020, 0.022];
const HALVES_S: [f64; 5] = [-0.010, 0.0, 0.010, 0.020, 0.030];

/// The same tried for a sound's own (s), and how often every sound's is found again about the others'.
const OWN_TAUS_S: [f64; 12] = [0.006, 0.008, 0.010, 0.012, 0.014, 0.016, 0.018, 0.020, 0.024, 0.028, 0.034, 0.040];
const OWN_HALVES_S: [f64; 10] = [-0.030, -0.020, -0.010, 0.0, 0.010, 0.020, 0.030, 0.040, 0.050, 0.060];
const ROUNDS: usize = 2;

/// The most sentences a sound's own pace is looked for in, those with it spread over them all.
const SENTENCES: usize = 250;

/// The shares of a diphthong's length tried for its second part's beginning, and what is taken for each until then.
const PARTS: [f64; 13] = [0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90];
const PART_AT_FIRST: f64 = 0.6;

/// A command less than this much of which is left is passed.
const PASSED: f64 = 1e-3;

/// A frame this far from what the commands make of it (octaves) weighs a quarter of one that is not: by the power under it (Tukey's of Student's t).
const APART_OCT: f64 = 0.08;
const APART_POWER: i32 = -2;

/// How many frames' worth each command is held to the middle of all that was read, so that one hardly said stands somewhere.
const HELD_FRAMES: f64 = 2.0;

/// How far from its sound a consonant's half looks for the voiced one it is named by, in sounds.
const LOOKS: usize = 3;

/// How often the frames are weighed again: while a search is on, and at its end.
const TURNS: usize = 4;
const TURNS_LAST: usize = 14;

/// Of the frames mostly a sound's, the share where the voice has come furthest to it; and how much of what was read there lies past where the sound may head, on either side.
const FURTHEST: f64 = 0.25;
const PAST_REACHED: f64 = 0.1;
const MOSTLY: f64 = 0.5;

/// How much of an approximant is about its middle.
const ABOUT_MIDDLE: f64 = 0.4;

/// How often the commands are gone over again about those held.
const SWEEPS: usize = 30;

/// The fewest frames a sound's resonances are found on.
const LEAST_FRAMES: f64 = 100.0;

/// Whether a sound's resonances are read: a vowel's, a glide's, a lateral's.
pub fn is_read(name: &str) -> bool {
    phone(name).is_some_and(|p| matches!(p.kind, Kind::Vowel | Kind::Diphthong | Kind::Glide) || p.manner == Some(Manner::Lateral))
}

/// Whether a sound is made with a passage of its own to open: a glide's, a lateral's.
fn is_approximant(name: &str) -> bool {
    phone(name).is_some_and(|p| p.kind == Kind::Glide || p.manner == Some(Manner::Lateral))
}

fn is_two(name: &str) -> bool {
    phone(name).is_some_and(|p| p.kind == Kind::Diphthong)
}

/// A sentence's commands: when each begins (s), and its name.
fn commands(heard: &Heard, parts: &BTreeMap<String, f64>) -> Vec<(f64, String)> {
    let names: Vec<&str> = heard.sounds.iter().map(|(_, name)| name.as_str()).collect();
    let near = |mut at: Box<dyn Iterator<Item = usize>>| at.find(|&k| is_read(names[k])).map_or(String::new(), |k| anywhere(names[k]));
    let mut out = Vec::new();
    for (k, &(begin_s, ref name)) in heard.sounds.iter().enumerate() {
        let end_s = heard.sounds.get(k + 1).map_or(begin_s, |next| next.0);
        let at = |share: f64| begin_s + share * (end_s - begin_s);
        if is_two(name) {
            let [first, second] = ends(name);
            out.extend([(begin_s, first), (at(parts.get(&anywhere(name)).copied().unwrap_or(PART_AT_FIRST)), second)]);
        } else if name.is_empty() || is_read(name) {
            out.push((begin_s, name.clone()));
        } else {
            let (before, after) = (near(Box::new((k.saturating_sub(LOOKS)..k).rev())), near(Box::new(k + 1..(k + 1 + LOOKS).min(names.len()))));
            out.extend([(begin_s, format!("{before}>{name}")), (at(HALF), format!("{name}>{after}"))]);
        }
    }
    out
}

/// Every frame as the commands make it: how much of each command it is, and the logarithms (octaves) read there; which sound's it is; and, of each command to an approximant, its first resonance as read about its middle (octaves).
#[derive(Default)]
struct Rows {
    names: BTreeMap<String, usize>,
    shares: Vec<(usize, f64)>,
    until: Vec<usize>,
    read: Vec<Three>,
    of: Vec<usize>,
    phones: Vec<String>,
    middles: BTreeMap<usize, Vec<f64>>,
}

impl Rows {
    /// Of these sentences, going so, their commands numbered as in `names` and on from there.
    fn of<'a>(said: impl IntoIterator<Item = &'a Heard>, moves: &Moves, names: &BTreeMap<String, usize>) -> Rows {
        let mut rows = Rows { names: names.clone(), ..Rows::default() };
        let mut phones = BTreeMap::new();
        for heard in said {
            let (mut row, mut each): (Vec<Target>, Vec<usize>) = (Vec::new(), Vec::new());
            let (mut first_s, mut last_s) = (None, f64::NEG_INFINITY);
            for (begin_s, name) in commands(heard, &moves.parts) {
                let n = rows.names.len();
                let Pace { tau_s, half_s } = moves.pace(&anywhere(&name));
                let begins_s = (begin_s + half_s - HALF_WAY_TAUS * tau_s).max(last_s + MIN_GESTURE_DURATION_S);
                if let Some(before) = row.last_mut() {
                    before.duration = begins_s - last_s;
                }
                row.push(Target { tau_s, ..Target::default() });
                each.push(*rows.names.entry(name).or_insert(n));
                (first_s, last_s) = (first_s.or(Some(begins_s)), begins_s);
            }
            let times: Vec<f64> = heard.frames.iter().map(|f| f.0).collect();
            let mut come: Vec<Vec<(usize, f64)>> = vec![Vec::new(); times.len()];
            for (k, &command) in each.iter().enumerate() {
                shares(&row, first_s.unwrap_or(0.0), (k, VALUE), &times, PASSED, &mut |frame, share| come[frame].push((command, share)));
            }
            for (&(at_s, sound, resonances), come) in heard.frames.iter().zip(come) {
                rows.shares.extend(come);
                rows.until.push(rows.shares.len());
                rows.read.push(resonances.map(f64::log2));
                let n = phones.len();
                rows.of.push(*phones.entry(anywhere(&heard.sounds[sound].1)).or_insert(n));
                let ((begin_s, name), end_s) = (&heard.sounds[sound], heard.sounds.get(sound + 1).map_or(at_s, |next| next.0));
                let about_middle = (at_s - begin_s - HALF * (end_s - begin_s)).abs() <= HALF * ABOUT_MIDDLE * (end_s - begin_s);
                if let Some(&command) = rows.names.get(name).filter(|_| about_middle && is_approximant(name)) {
                    rows.middles.entry(command).or_default().push(resonances[0].log2());
                }
            }
        }
        rows.phones = vec![String::new(); phones.len()];
        phones.into_iter().for_each(|(name, k)| rows.phones[k] = name);
        rows
    }

    fn each(&self) -> impl Iterator<Item = (&[(usize, f64)], &Three)> {
        let from = std::iter::once(0).chain(self.until.iter().copied());
        from.zip(&self.until).zip(&self.read).map(|((from, &until), read)| (&self.shares[from..until], read))
    }

    /// How far each frame is from what `targets` make of it, in each resonance (octaves).
    fn off(&self, targets: &[Three]) -> Vec<Three> {
        self.each().map(|(shares, read)| std::array::from_fn(|d| read[d] - shares.iter().map(|&(c, share)| share * targets[c][d]).sum::<f64>())).collect()
    }

    /// Where each command that is to a single sound may head, in each resonance (octaves): within the middle of what was read where the voice had come furthest to it; any other anywhere.
    fn reached(&self) -> Vec<[(f64, f64); TRIPLE]> {
        let mut read = vec![Vec::new(); self.names.len()];
        for (shares, at) in self.each() {
            shares.iter().filter(|(_, share)| *share >= MOSTLY).for_each(|&(command, share)| read[command].push((share, *at)));
        }
        let mut bounds = vec![[(f64::NEG_INFINITY, f64::INFINITY); TRIPLE]; self.names.len()];
        for (_, &command) in self.names.iter().filter(|(name, _)| is_read(name)) {
            let come = &mut read[command];
            come.sort_by(|a, b| b.0.total_cmp(&a.0));
            come.truncate((FURTHEST * come.len() as f64).ceil() as usize);
            for (d, bound) in bounds[command].iter_mut().enumerate() {
                let mut all: Vec<f64> = come.iter().map(|(_, r)| r[d]).collect();
                all.sort_by(f64::total_cmp);
                if let Some(last) = all.len().checked_sub(1) {
                    let at = |share: f64| all[(share * last as f64).round() as usize];
                    *bound = (at(PAST_REACHED), at(1.0 - PAST_REACHED));
                }
            }
            if let Some(mut read) = self.middles.get(&command).cloned() {
                read.sort_by(f64::total_cmp);
                let at = |share: f64| read[(share * (read.len() - 1) as f64).round() as usize];
                bounds[command][0] = (at(PAST_REACHED), at(HALF));
            }
        }
        bounds
    }

    /// The commands (octaves), from `targets` on, the frames weighed so many times again by how far they are from them.
    fn solved(&self, targets: Option<Vec<Three>>, turns: usize) -> Result<Vec<Three>, String> {
        let n = self.names.len();
        let middle: Three = std::array::from_fn(|d| {
            let mut all: Vec<f64> = self.read.iter().map(|r| r[d]).collect();
            all.sort_by(f64::total_cmp);
            all.get(all.len() / 2).copied().unwrap_or(0.0)
        });
        let bounds = self.reached();
        let mut now = targets;
        for _ in 0..turns {
            let weights: Vec<f64> = match &now {
                Some(targets) => self.off(targets).iter().map(|off| (1.0 + (off.iter().fold(0.0f64, |most, x| most.max(x.abs())) / APART_OCT).powi(2)).powi(APART_POWER)).collect(),
                None => vec![1.0; self.read.len()],
            };
            let mut normal = vec![0.0; n * n];
            let mut right = vec![[0.0; TRIPLE]; n];
            for ((shares, read), weight) in self.each().zip(weights) {
                for &(i, share) in shares {
                    for &(j, other) in shares.iter().filter(|(j, _)| *j <= i) {
                        normal[i * n + j] += weight * share * other;
                    }
                    (0..TRIPLE).for_each(|d| right[i][d] += weight * share * (read[d] - middle[d]));
                }
            }
            (0..n).for_each(|i| normal[i * n + i] += HELD_FRAMES);
            let whole: Vec<Vec<(usize, f64)>> = {
                let mut rows = vec![Vec::new(); n];
                for i in 0..n {
                    for j in (0..i).filter(|&j| normal[i * n + j] != 0.0) {
                        rows[i].push((j, normal[i * n + j]));
                        rows[j].push((i, normal[i * n + j]));
                    }
                }
                rows
            };
            let own: Vec<f64> = (0..n).map(|i| normal[i * n + i]).collect();
            let mut solved = vec![middle; n];
            if now.is_none() {
                cholesky_factor(&mut normal, n).ok_or("where the resonances are heading: no least squares")?;
            }
            for d in 0..TRIPLE {
                let b: Vec<f64> = right.iter().map(|r| r[d]).collect();
                let mut x = now.as_ref().map_or_else(|| cholesky_solved(&normal, &b, n), |targets| targets.iter().map(|t| t[d] - middle[d]).collect());
                let held = |i: usize, x: f64| x.clamp(bounds[i][d].0 - middle[d], bounds[i][d].1 - middle[d]);
                (0..n).for_each(|i| x[i] = held(i, x[i]));
                for _ in 0..SWEEPS {
                    for i in 0..n {
                        x[i] = held(i, (b[i] - whole[i].iter().map(|&(j, a)| a * x[j]).sum::<f64>()) / own[i]);
                    }
                }
                x.into_iter().zip(&mut solved).for_each(|(x, out)| out[d] += x);
            }
            now = Some(solved);
        }
        now.ok_or_else(|| "where the resonances are heading: never solved".into())
    }

    /// How many frames' worth of each command was read.
    fn frames(&self) -> Vec<f64> {
        let mut frames = vec![0.0; self.names.len()];
        self.shares.iter().for_each(|&(command, share)| frames[command] += share);
        frames
    }

    /// How far past what the single sounds of `targets` span the second part of the diphthong `name` heads, in the resonance furthest past (octaves).
    fn past(&self, targets: &[Three], name: &str) -> f64 {
        let frames = self.frames();
        let single: Vec<Three> = self.names.iter().filter(|(name, &k)| is_read(name) && frames[k] >= LEAST_FRAMES).map(|(_, &k)| targets[k]).collect();
        let bound = |d: usize, pick: fn(f64, f64) -> f64| single.iter().map(|t| t[d]).reduce(pick);
        let Some(at) = self.names.get(&ends(name)[1]).map(|&k| targets[k]) else { return 0.0 };
        (0..TRIPLE).filter_map(|d| Some((bound(d, f64::min)? - at[d]).max(at[d] - bound(d, f64::max)?))).fold(0.0, f64::max)
    }

    /// How far the frames of `phone` -- or all of them -- are from what `targets` make of them (octaves), each no more than one plainly misread.
    fn left(&self, targets: &[Three], phone: Option<&str>) -> f64 {
        let of = |k: usize| phone.is_none_or(|p| self.phones[self.of[k]] == p);
        let kept: Vec<f64> = self.off(targets).iter().enumerate().filter(|(k, _)| of(*k)).flat_map(|(_, off)| off.map(|x| x.abs().min(SIX * APART_OCT))).collect();
        kept.iter().sum::<f64>() / kept.len().max(1) as f64
    }
}

/// A pace of those tried for a sound's own, and those next to it in either of its two or in both: a slower approach begun as much earlier leaves nearly as much as it, so that neither alone finds the way along.
fn beside(at: Pace) -> Vec<Pace> {
    let near = |tried: &[f64], x: f64| -> Vec<f64> { tried.iter().position(|t| *t == x).map_or(vec![x], |k| tried[k.saturating_sub(1)..(k + PAIR).min(tried.len())].to_vec()) };
    let (taus, halves) = (near(&OWN_TAUS_S, at.tau_s), near(&OWN_HALVES_S, at.half_s));
    std::iter::once(at).chain(taus.iter().flat_map(|&tau_s| halves.iter().map(move |&half_s| Pace { tau_s, half_s }))).collect()
}

/// The least of what is tried: by how far past its bounds it is, and among those as far by what it leaves.
fn least<T>(tried: impl Iterator<Item = Result<([f64; PAIR], T), String>>) -> Result<T, String> {
    let all: Vec<([f64; PAIR], T)> = tried.collect::<Result<_, _>>()?;
    all.into_iter().min_by(|([a, b], _), ([c, d], _)| a.total_cmp(c).then(b.total_cmp(d))).map(|(_, x)| x).ok_or_else(|| "where the resonances are heading: nothing tried".into())
}

/// Sentences with the unstressed sounds told apart only where their speaker is heard to stress the same often enough for it to be found by itself.
fn told_apart(said: &[Heard]) -> Vec<Heard> {
    let mut frames: BTreeMap<&str, f64> = BTreeMap::new();
    said.iter().flat_map(|h| h.frames.iter().map(|f| h.sounds[f.1].1.as_str())).for_each(|name| *frames.entry(name).or_default() += 1.0);
    let alone = |name: &str| stressed(name).filter(|same| frames.get(same).copied().unwrap_or(0.0) < LEAST_FRAMES).map(str::to_string);
    said.iter().map(|h| Heard { sounds: h.sounds.iter().map(|(at_s, name)| (*at_s, alone(name).unwrap_or_else(|| name.clone()))).collect(), frames: h.frames.clone() }).collect()
}

/// One speaker's sounds and how its resonances go between them, from its sentences.
pub fn heading(said: &[Heard]) -> Result<Spoken, String> {
    let said = &told_apart(said)[..];
    let twos: Vec<String> = said.iter().flat_map(|h| &h.sounds).map(|(_, name)| anywhere(name)).filter(|name| is_two(name)).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let first = |tau_s: f64, half_s: f64| Moves { any: Pace { tau_s, half_s }, own: BTreeMap::new(), parts: twos.iter().map(|name| (name.clone(), PART_AT_FIRST)).collect() };
    let none = BTreeMap::new();
    let mut moves = least(TAUS_S.iter().flat_map(|&tau| HALVES_S.map(|half| first(tau, half))).map(|moves| {
        let rows = Rows::of(said, &moves, &none);
        Ok(([0.0, rows.left(&rows.solved(None, TURNS)?, None)], moves))
    }))?;
    let shares = |moves: &mut Moves| -> Result<(), String> {
        for name in &twos {
            *moves = least(PARTS.iter().map(|&part| {
                let mut tried = moves.clone();
                tried.parts.insert(name.clone(), part);
                let rows = Rows::of(said, &tried, &none);
                let targets = rows.solved(None, TURNS)?;
                Ok(([rows.past(&targets, name), rows.left(&targets, Some(name))], tried))
            }))?;
        }
        Ok(())
    };
    shares(&mut moves)?;
    shares(&mut moves)?;
    let singles: std::collections::BTreeSet<String> = said.iter().flat_map(|h| &h.sounds).filter(|(_, name)| is_read(name)).flat_map(|(_, name)| if is_two(name) { ends(&anywhere(name)).to_vec() } else { vec![anywhere(name)] }).collect();
    for round in 0..ROUNDS {
        let whole = Rows::of(said, &moves, &none);
        let targets = whole.solved(None, TURNS)?;
        let frames = whole.frames();
        for name in singles.iter().filter(|name| whole.names.get(*name).is_some_and(|&k| frames[k] >= LEAST_FRAMES)) {
            let phone = name.trim_end_matches("(1)").trim_end_matches("(2)");
            let with: Vec<&Heard> = said.iter().filter(|h| h.sounds.iter().any(|(_, sound)| anywhere(sound) == phone)).collect();
            let some = || with.iter().step_by(with.len().div_ceil(SENTENCES).max(1)).copied();
            let among = |paces: Vec<Pace>, moves: Moves| {
                least(paces.into_iter().map(|pace| {
                    let mut tried = moves.clone();
                    tried.own.insert(name.clone(), pace);
                    let rows = Rows::of(some(), &tried, &whole.names);
                    Ok(([0.0, rows.left(&rows.solved(Some(targets.clone()), TURNS)?, None)], tried))
                }))
            };
            let Pace { half_s, .. } = moves.pace(name);
            moves = among(OWN_TAUS_S.map(|tau_s| Pace { tau_s, half_s }).to_vec(), moves)?;
            if !name.ends_with("(2)") {
                let Pace { tau_s, .. } = moves.pace(name);
                moves = among(OWN_HALVES_S.map(|half_s| Pace { tau_s, half_s }).to_vec(), moves)?;
                loop {
                    let from = moves.pace(name);
                    moves = among(beside(from), moves)?;
                    if moves.pace(name) == from {
                        break;
                    }
                }
            }
        }
        if round + 1 < ROUNDS {
            shares(&mut moves)?;
        }
    }
    let rows = Rows::of(said, &moves, &none);
    let targets = rows.solved(None, TURNS_LAST)?;
    let frames = rows.frames();
    let at = |name: &str| rows.names.get(name).filter(|&&k| frames[k] >= LEAST_FRAMES).map(|&k| targets[k].map(f64::exp2));
    let read: std::collections::BTreeSet<&String> = said.iter().flat_map(|h| &h.sounds).map(|(_, name)| name).filter(|name| is_read(name) && stressed(name).is_none()).collect();
    let sounds: Sounds = read.into_iter().filter_map(|name| Some((name.clone(), if is_two(name) { ends(name).iter().map(|end| at(end)).collect::<Option<Vec<Three>>>()? } else { vec![at(name)?] }))).collect();
    moves.parts.retain(|name, _| sounds.contains_key(name));
    moves.own.retain(|name, _| sounds.contains_key(name.trim_end_matches("(1)").trim_end_matches("(2)")));
    Ok(Spoken { moves, sounds })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::v24::gestural::param_state;

    /** What a voice was commanded to is found again from where the engine's own approach took its resonances, short sounds that
        never reach it among them: its targets, its time constant, when it is half way, the sound it goes to more slowly than to the others, and
        where a diphthong's second part begins. */
    #[test]
    fn what_was_commanded_is_found_from_what_was_reached() {
        let targets: BTreeMap<&str, Three> = BTreeMap::from([("i:", [300.0, 2500.0, 2900.0]), ("a", [750.0, 1200.0, 2600.0]), ("u:", [340.0, 1100.0, 2500.0]), ("w", [330.0, 700.0, 2300.0]), ("aI(1)", [760.0, 1250.0, 2600.0]), ("aI(2)", [420.0, 2300.0, 2700.0])]);
        let (tau_s, half_s, part) = (0.016, 0.010, 0.7);
        let (any, slow) = (Pace { tau_s, half_s }, Pace { tau_s: 0.028, half_s: 0.030 });
        let order = ["i:", "a", "w", "u:", "aI", "i:", "w", "a", "u:", "i:", "aI", "w", "i:", "u:", "a", "aI", "u:", "w"];
        let said: Vec<Heard> = (0..18)
            .map(|s| {
                let mut at = 0.0;
                let mut sounds: Vec<(f64, String)> = Vec::new();
                for k in 0..order.len() {
                    sounds.push((at, order[(k + s) % order.len()].to_string()));
                    at += 0.05 + 0.02 * ((3 * k + 5 * s) % 7) as f64;
                }
                sounds.push((at, String::new()));
                let mut commands: Vec<(f64, Three, f64)> = Vec::new();
                for (k, (begin, name)) in sounds.iter().enumerate().take(order.len()) {
                    let each = match name.as_str() {
                        "aI" => vec![(*begin, "aI(1)", any), (begin + part * (sounds[k + 1].0 - begin), "aI(2)", any)],
                        "u:" => vec![(*begin, "u:", slow)],
                        name => vec![(*begin, name, any)],
                    };
                    commands.extend(each.into_iter().map(|(at_s, name, pace)| (at_s + pace.half_s - HALF_WAY_TAUS * pace.tau_s, targets[name], pace.tau_s)));
                }
                let from_s = commands[0].0;
                let laid: [Vec<Target>; 3] = std::array::from_fn(|d| {
                    let until = commands.iter().skip(1).map(|c| c.0).chain([f64::MAX]);
                    commands.iter().zip(until).map(|(&(at_s, to, tau_s), until)| Target { duration: until - at_s, value: to[d].log2(), tau_s, ..Target::default() }).collect()
                });
                let stands = |t: f64| laid.each_ref().map(|to| param_state(&mut to.clone(), None, t - from_s).unwrap().state[0].exp2());
                let frames = (0..order.len())
                    .flat_map(|k| (1..).map(move |j| 0.005 * j as f64).map(|t| (t, k)).take_while(|(t, _)| *t < 0.17).collect::<Vec<_>>())
                    .filter_map(|(t, k)| (sounds[k].0 + t < sounds[k + 1].0).then_some((sounds[k].0 + t, k)))
                    .map(|(t, k)| (t, k, stands(t)))
                    .collect();
                Heard { sounds, frames }
            })
            .collect();
        let whole = heading(&said).unwrap();
        let soft: Vec<Heard> = said.iter().enumerate().map(|(s, h)| Heard { sounds: h.sounds.iter().map(|(at, name)| (*at, if s % 2 == 0 && name == "a" || name == "i:" { crate::environment::unstressed(name) } else { name.clone() })).collect(), frames: h.frames.clone() }).collect();
        let found = heading(&soft).unwrap();
        assert!(found.sounds.keys().eq(whole.sounds.keys()), "a vowel never stressed is found from all of them, and none unstressed is written: {:?}", found.sounds.keys());
        assert_eq!((found.moves.pace("i:"), found.moves.pace("a"), found.moves.pace("u:"), found.moves.parts["aI"]), (any, any, slow, part));
        for (name, at) in targets {
            let own = match name.strip_suffix("(1)").map(|n| (n, 0)).or(name.strip_suffix("(2)").map(|n| (n, 1))) {
                Some((two, end)) => found.sounds[two][end],
                None => found.sounds[name][0],
            };
            (0..3).for_each(|d| assert!((1200.0 * (own[d] / at[d]).log2()).abs() < 60.0, "{name}: {own:?} for {at:?}"));
        }
    }
}
