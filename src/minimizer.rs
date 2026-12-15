use std::collections::VecDeque;

const INVALID: u8 = 0xFF;
const BASE_LUT: [u8; 256] = {
    let mut lut = [INVALID; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut
};

#[inline(always)]
fn base_code(c: u8) -> u8 {
    BASE_LUT[c as usize]
}

pub const SPACED_PATTERN: &str = "1111111111111111101010101010101";
pub const TOGGLE_MASK: u64 = 0xe37e28c4271b5a2d;

pub struct MinimizerScanner {
    k: usize,
    l: usize,
    spaced_seed_mask: u64,
    toggle_mask: u64,
    lmer_mask: u64,
    rc_shift: usize,
}

impl MinimizerScanner {
    pub fn new(k: usize, l: usize, spaced_seed_mask: u64, toggle_mask: u64) -> Self {
        assert!((1..=31).contains(&l), "l must be in 1..=31");
        assert!(k >= l, "k too small! k has to be >= l");
        let lmer_mask = (1u64 << (l * 2)) - 1;
        Self {
            k,
            l,
            spaced_seed_mask,
            toggle_mask: toggle_mask & lmer_mask,
            lmer_mask,
            rc_shift: (l - 1) * 2,
        }
    }

    pub fn scan_into(&self, seq: &[u8], out: &mut Vec<u64>) {
        self.scan_with_queue(seq, out, &mut VecDeque::new());
    }

    pub(crate) fn scan_with_queue(
        &self,
        seq: &[u8],
        out: &mut Vec<u64>,
        queue: &mut VecDeque<(u64, usize)>,
    ) {
        out.clear();
        queue.clear();

        if seq.len() < self.k {
            return;
        }

        let num_kmers = seq.len() - self.k + 1;
        out.reserve(num_kmers);
        queue.reserve(self.k - self.l + 1);

        let k = self.k;
        let l = self.l;
        let lmer_mask = self.lmer_mask;
        let spaced_seed_mask = self.spaced_seed_mask;
        let toggle_mask = self.toggle_mask;
        let rc_shift = self.rc_shift;
        let has_spaced_seed = spaced_seed_mask != 0;

        let mut lmer: u64 = 0;
        let mut rc_lmer: u64 = 0;
        let mut valid: usize = 0;

        for (i, &base) in seq.iter().enumerate() {
            let code = base_code(base);
            if code == INVALID {
                lmer = 0;
                rc_lmer = 0;
                valid = 0;
                queue.clear();

                if i + 1 >= k {
                    out.push(u64::MAX);
                }
                continue;
            }

            lmer = ((lmer << 2) | code as u64) & lmer_mask;
            rc_lmer = (rc_lmer >> 2) | (((3 - code) as u64) << rc_shift);
            valid += 1;

            if valid >= l {
                let can_lmer = lmer.min(rc_lmer);
                let mut can = can_lmer;
                if has_spaced_seed {
                    can &= spaced_seed_mask;
                }
                let candidate = can ^ toggle_mask;

                let start = (i + 1).saturating_sub(k);
                if queue.front().is_some_and(|&(_, pos)| pos < start) {
                    queue.pop_front();
                }
                while queue.back().is_some_and(|&(value, _)| value >= candidate) {
                    queue.pop_back();
                }
                queue.push_back((candidate, i + 1 - l));
            }

            if i + 1 < k {
                continue;
            }

            if valid >= k {
                let (min_val, _) = queue[0];
                out.push(min_val ^ toggle_mask);
            } else {
                out.push(u64::MAX);
            }
        }

        debug_assert_eq!(
            out.len(),
            num_kmers,
            "scan_into output length {} != expected {} for seq len {}",
            out.len(),
            num_kmers,
            seq.len()
        );
    }

    pub fn k(&self) -> usize {
        self.k
    }
}

// It has the same configuration as Kraken2's default space seed mask pattern
pub fn create_spaced_seed_mask(pattern: &str) -> u64 {
    let mut mask: u64 = 0;
    for (pos, ch) in pattern.chars().rev().enumerate() {
        if ch == '1' {
            mask |= 3u64 << (2 * pos);
        }
    }
    mask
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ambiguous_windows_and_long_runs() {
        let mut out = Vec::new();
        for k in [35, 94, 120] {
            let scan =
                MinimizerScanner::new(k, 31, create_spaced_seed_mask(SPACED_PATTERN), TOGGLE_MASK);
            let mut seq = vec![b'A'; 2 * k];
            seq[k] = b'N';
            seq.extend(vec![b'C'; 2 * k]);
            scan.scan_into(&seq, &mut out);
            let mut single = Vec::new();
            for (i, window) in seq.windows(k).enumerate() {
                scan.scan_into(window, &mut single);
                assert_eq!(out[i], single[0]);
                assert_eq!(out[i] == u64::MAX, window.contains(&b'N'));
            }
        }
    }
}
