//! POSIX extended regular expressions (glibc `regcomp(REG_EXTENDED | REG_NOSUB)`), translated to the
//! syntax of the `regex` crate.
//!
//! Known gaps against glibc: back-references (`\1`) are rejected, `{,n}` is not accepted, and glibc's
//! equivalence classes / collating symbols (`[[=a=]]`, `[[.hyphen.]]`) only support single characters.
//! Matching is byte-oriented with `.` matching any byte including newline, like `regexec` in the C
//! locale without `REG_NEWLINE`.

use regex::bytes::{Regex, RegexBuilder};

/// Compile `pattern` (bytes, up to the first NUL) as a POSIX ERE.
pub fn compile(pattern: &[u8]) -> Result<Regex, String> {
    let text =
        std::str::from_utf8(pattern).map_err(|_| "Invalid regular expression".to_string())?;
    let translated = translate(text)?;
    RegexBuilder::new(&translated)
        .unicode(!translated.is_ascii())
        .dot_matches_new_line(true)
        .size_limit(10 << 20)
        .build()
        .map_err(|e| e.to_string())
}

fn push_literal(out: &mut String, c: char) {
    let mut b = [0u8; 4];
    out.push_str(&regex::escape(c.encode_utf8(&mut b)));
}

/// Translate to `regex` syntax. Tracks the start of the previous atom so that stacked quantifiers
/// (`a+?`, `a**`, which ERE reads as nested repetition) can be wrapped in a group.
fn translate(p: &str) -> Result<String, String> {
    let chars: Vec<char> = p.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    // Start (in `out`) of the last complete atom; None at the start / after `(` and `|`.
    let mut atom: Option<usize> = None;
    let mut groups: Vec<usize> = Vec::new();
    let mut prev_quant = false;
    let bad = |m: &str| Err(m.to_string());
    while i < chars.len() {
        let c = chars[i];
        let mut quant = false;
        match c {
            '\\' => {
                i += 1;
                let Some(&e) = chars.get(i) else {
                    return bad("Trailing backslash");
                };
                let start = out.len();
                match e {
                    'w' | 'W' | 's' | 'S' | 'b' | 'B' => {
                        out.push_str("(?-u:\\");
                        out.push(e);
                        out.push(')');
                    }
                    '<' => out.push_str("(?-u:\\b{start})"),
                    '>' => out.push_str("(?-u:\\b{end})"),
                    '`' => out.push_str("\\A"),
                    '\'' => out.push_str("\\z"),
                    '1'..='9' => return bad("Invalid back reference"),
                    _ => push_literal(&mut out, e),
                }
                atom = Some(start);
            }
            '[' => {
                let start = out.len();
                i = bracket(&chars, i, &mut out)?;
                atom = Some(start);
                prev_quant = false;
                continue;
            }
            '(' => {
                if chars.get(i + 1) == Some(&'?') {
                    return bad("Invalid preceding regular expression");
                }
                groups.push(out.len());
                out.push('(');
                atom = None;
                prev_quant = false;
                i += 1;
                continue;
            }
            ')' => {
                let Some(start) = groups.pop() else {
                    // glibc (RE_UNMATCHED_RIGHT_PAREN_ORD) treats a stray `)` as a literal.
                    out.push_str("\\)");
                    atom = Some(out.len() - 2);
                    i += 1;
                    prev_quant = false;
                    continue;
                };
                out.push(')');
                atom = Some(start);
            }
            '|' => {
                out.push('|');
                atom = None;
                prev_quant = false;
                i += 1;
                continue;
            }
            '*' | '+' | '?' => {
                let Some(a) = atom else {
                    return bad("Invalid preceding regular expression");
                };
                if prev_quant {
                    out.insert_str(a, "(?:");
                    out.push(')');
                }
                out.push(c);
                quant = true;
            }
            '{' => {
                let Some(a) = atom else {
                    return bad("Invalid preceding regular expression");
                };
                // Interval: `{n}`, `{n,}`, `{n,m}`.
                let mut j = i + 1;
                let mut body = String::new();
                while let Some(&d) = chars.get(j) {
                    if d == '}' {
                        break;
                    }
                    body.push(d);
                    j += 1;
                }
                if chars.get(j) != Some(&'}') {
                    return bad("Unmatched { or \\{");
                }
                let ok = {
                    let mut parts = body.splitn(2, ',');
                    let lo = parts.next().unwrap_or("");
                    let hi = parts.next();
                    !lo.is_empty()
                        && lo.bytes().all(|b| b.is_ascii_digit())
                        && hi.is_none_or(|h| h.bytes().all(|b| b.is_ascii_digit()))
                };
                if !ok {
                    return bad("Invalid content of \\{\\}");
                }
                if prev_quant {
                    out.insert_str(a, "(?:");
                    out.push(')');
                }
                out.push('{');
                out.push_str(&body);
                out.push('}');
                quant = true;
                i = j;
            }
            '^' | '$' => {
                out.push(c);
                atom = None;
                i += 1;
                prev_quant = false;
                continue;
            }
            '.' => {
                let start = out.len();
                out.push('.');
                atom = Some(start);
            }
            _ => {
                let start = out.len();
                push_literal(&mut out, c);
                atom = Some(start);
            }
        }
        prev_quant = quant;
        i += 1;
    }
    if !groups.is_empty() {
        return bad("Unmatched ( or \\(");
    }
    Ok(out)
}

/// Translate the bracket expression starting at `chars[i] == '['`; returns the index after `]`.
fn bracket(chars: &[char], mut i: usize, out: &mut String) -> Result<usize, String> {
    let unmatched = || Err("Unmatched [, [^, [:, [., or [=".to_string());
    i += 1;
    out.push('[');
    if chars.get(i) == Some(&'^') {
        out.push('^');
        i += 1;
    }
    // glibc: the pattern ending right after `[` or `[^` is REG_BADPAT, not REG_EBRACK.
    if chars.get(i).is_none() {
        return Err("Invalid regular expression".to_string());
    }
    let mut first = true;
    // Whether the previous emitted item can start a range.
    let mut can_range = false;
    loop {
        let Some(&c) = chars.get(i) else {
            return unmatched();
        };
        if c == ']' && !first {
            out.push(']');
            return Ok(i + 1);
        }
        first = false;
        if c == '[' && matches!(chars.get(i + 1), Some(':' | '.' | '=')) {
            let kind = chars[i + 1];
            let mut j = i + 2;
            let mut name = String::new();
            loop {
                match (chars.get(j), chars.get(j + 1)) {
                    (Some(&k), Some(&']')) if k == kind => break,
                    (Some(&k), _) => name.push(k),
                    (None, _) => return unmatched(),
                }
                j += 1;
            }
            i = j + 2;
            if kind == ':' {
                if !matches!(
                    name.as_str(),
                    "alpha"
                        | "digit"
                        | "alnum"
                        | "upper"
                        | "lower"
                        | "space"
                        | "blank"
                        | "punct"
                        | "print"
                        | "graph"
                        | "cntrl"
                        | "xdigit"
                ) {
                    return Err("Invalid character class name".to_string());
                }
                out.push_str("[:");
                out.push_str(&name);
                out.push_str(":]");
                can_range = false;
            } else {
                let mut it = name.chars();
                match (it.next(), it.next()) {
                    (Some(ch), None) => {
                        push_class_char(out, ch);
                        can_range = true;
                    }
                    _ => return Err("Invalid collation character".to_string()),
                }
            }
            continue;
        }
        if c == '-' && can_range && chars.get(i + 1).is_some_and(|&n| n != ']') {
            out.push('-');
            i += 1;
            // The range end: a plain character (possibly `[.x.]`, rare, not supported).
            let Some(&end) = chars.get(i) else {
                return unmatched();
            };
            push_class_char(out, end);
            i += 1;
            can_range = false;
            continue;
        }
        push_class_char(out, c);
        can_range = true;
        i += 1;
    }
}

fn push_class_char(out: &mut String, c: char) {
    if matches!(c, '\\' | '[' | ']' | '^' | '-' | '&' | '~' | '|') {
        out.push('\\');
    }
    out.push(c);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(p: &str, s: &str) -> bool {
        compile(p.as_bytes()).unwrap().is_match(s.as_bytes())
    }

    #[test]
    fn basics() {
        assert!(m("^r00[1-3]$", "r002"));
        assert!(!m("^r00[1-3]$", "r004"));
        assert!(m("a+b?c", "xaac"));
        assert!(m("(ab|cd)e", "cde"));
        assert!(m("a.c", "a\nc"));
        assert!(m("[[:digit:]]{2}", "x42"));
        assert!(m("[]a]", "]"));
        assert!(m("[a\\]", "\\"));
        assert!(m("a)", "a)"));
    }

    #[test]
    fn stacked_quantifiers_and_errors() {
        assert!(m("^a+?$", ""));
        assert!(m("^a**$", "aaa"));
        assert!(compile(b"*a").is_err());
        assert!(compile(b"(?i)a").is_err());
        assert!(compile(b"a{2,1}").is_err());
        assert!(compile(b"[a").is_err());
        assert!(compile(b"(a").is_err());
        assert!(compile(b"\\1").is_err());
    }

    #[test]
    fn escapes() {
        assert!(m("\\.", "a.b"));
        assert!(!m("\\.", "ab"));
        assert!(m("\\bfoo\\b", "a foo b"));
        assert!(m("\\<foo\\>", "a foo b"));
        assert!(m("\\d", "d"));
        assert!(!m("\\d", "5"));
        // Non-ASCII literal combined with POSIX/Perl shorthands (without regex unicode-perl tables).
        assert!(m("é\\w+", "éabc"));
        assert!(m("é\\s+\\<bar\\>", "é  bar "));
    }
}
