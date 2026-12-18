//! Minimal RFC 8259 JSON parser used for cloud credential metadata, token responses, and htsget
//! tickets without pulling `serde_json` into the binary.

use std::io;

#[derive(Clone, Debug, PartialEq)]
pub(super) enum Json {
    Null,
    Bool(bool),
    Num(String),
    Str(String),
    Arr(Vec<Json>),
    Obj(Vec<(String, Json)>),
}

impl Json {
    pub(super) fn get(&self, key: &str) -> Option<&Json> {
        let Self::Obj(entries) = self else {
            return None;
        };
        entries.iter().rev().find(|(k, _)| k == key).map(|(_, v)| v)
    }

    pub(super) fn as_str(&self) -> Option<&str> {
        match self {
            Self::Str(s) => Some(s),
            _ => None,
        }
    }

    pub(super) fn as_arr(&self) -> Option<&[Json]> {
        match self {
            Self::Arr(a) => Some(a),
            _ => None,
        }
    }

    pub(super) fn as_obj(&self) -> Option<&[(String, Json)]> {
        match self {
            Self::Obj(o) => Some(o),
            _ => None,
        }
    }

    pub(super) fn as_u64(&self) -> Option<u64> {
        match self {
            Self::Num(n) => n.parse().ok(),
            _ => None,
        }
    }
}

pub(super) fn parse(input: &str) -> io::Result<Json> {
    let mut p = Parser {
        b: input.as_bytes(),
        i: 0,
    };
    let val = p.value(0)?;
    p.ws();
    if p.i != p.b.len() {
        return Err(p.err("trailing characters after JSON value"));
    }
    Ok(val)
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn err(&self, msg: &str) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid JSON at byte {}: {msg}", self.i),
        )
    }

    fn ws(&mut self) {
        while let Some(&c) = self.b.get(self.i) {
            if matches!(c, b' ' | b'\t' | b'\r' | b'\n') {
                self.i += 1;
            } else {
                break;
            }
        }
    }

    fn peek(&self) -> Option<u8> {
        self.b.get(self.i).copied()
    }

    fn next(&mut self) -> io::Result<u8> {
        let c = self.peek().ok_or_else(|| self.err("unexpected EOF"))?;
        self.i += 1;
        Ok(c)
    }

    fn value(&mut self, depth: usize) -> io::Result<Json> {
        if depth > 64 {
            return Err(self.err("JSON nesting too deep"));
        }
        self.ws();
        match self.peek().ok_or_else(|| self.err("unexpected EOF"))? {
            b'"' => self.string().map(Json::Str),
            b'{' => self.object(depth + 1),
            b'[' => self.array(depth + 1),
            b't' => self.literal(b"true", Json::Bool(true)),
            b'f' => self.literal(b"false", Json::Bool(false)),
            b'n' => self.literal(b"null", Json::Null),
            b'-' | b'0'..=b'9' => self.number(),
            _ => Err(self.err("unexpected token")),
        }
    }

    fn literal(&mut self, lit: &[u8], val: Json) -> io::Result<Json> {
        if self.b[self.i..].starts_with(lit) {
            self.i += lit.len();
            Ok(val)
        } else {
            Err(self.err("unexpected literal"))
        }
    }

    fn number(&mut self) -> io::Result<Json> {
        let start = self.i;
        if self.peek() == Some(b'-') {
            self.i += 1;
        }
        match self.peek() {
            Some(b'0') => self.i += 1,
            Some(b'1'..=b'9') => {
                while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                    self.i += 1;
                }
            }
            _ => return Err(self.err("invalid number")),
        }
        if self.peek() == Some(b'.') {
            self.i += 1;
            if !self.peek().is_some_and(|c| c.is_ascii_digit()) {
                return Err(self.err("invalid fraction"));
            }
            while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                self.i += 1;
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            self.i += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.i += 1;
            }
            if !self.peek().is_some_and(|c| c.is_ascii_digit()) {
                return Err(self.err("invalid exponent"));
            }
            while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                self.i += 1;
            }
        }
        Ok(Json::Num(
            std::str::from_utf8(&self.b[start..self.i])
                .map_err(|_| self.err("non-UTF-8 number"))?
                .to_string(),
        ))
    }

    fn hex4(&mut self) -> io::Result<u16> {
        if self.i + 4 > self.b.len() {
            return Err(self.err("truncated \\u escape"));
        }
        let s = std::str::from_utf8(&self.b[self.i..self.i + 4])
            .map_err(|_| self.err("invalid \\u escape"))?;
        self.i += 4;
        u16::from_str_radix(s, 16).map_err(|_| self.err("invalid \\u hex"))
    }

    fn string(&mut self) -> io::Result<String> {
        if self.next()? != b'"' {
            return Err(self.err("expected '\"'"));
        }
        let mut out = String::new();
        loop {
            let start = self.i;
            while let Some(&c) = self.b.get(self.i) {
                if c == b'"' || c == b'\\' {
                    break;
                }
                if c < 0x20 {
                    return Err(self.err("unescaped control character in string"));
                }
                self.i += 1;
            }
            let chunk = std::str::from_utf8(&self.b[start..self.i])
                .map_err(|_| self.err("invalid UTF-8 in string"))?;
            out.push_str(chunk);
            match self.next()? {
                b'"' => return Ok(out),
                b'\\' => match self.next()? {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'b' => out.push('\x08'),
                    b'f' => out.push('\x0c'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    b'u' => {
                        let u = self.hex4()?;
                        if (0xD800..=0xDBFF).contains(&u) {
                            if !self.b[self.i..].starts_with(b"\\u") {
                                return Err(self.err("unpaired high surrogate"));
                            }
                            self.i += 2;
                            let lo = self.hex4()?;
                            if !(0xDC00..=0xDFFF).contains(&lo) {
                                return Err(self.err("invalid low surrogate"));
                            }
                            let cp = 0x10000
                                + ((u32::from(u) - 0xD800) << 10)
                                + (u32::from(lo) - 0xDC00);
                            out.push(char::from_u32(cp).ok_or_else(|| self.err("bad surrogate"))?);
                        } else if (0xDC00..=0xDFFF).contains(&u) {
                            return Err(self.err("unpaired low surrogate"));
                        } else {
                            out.push(
                                char::from_u32(u32::from(u))
                                    .ok_or_else(|| self.err("bad codepoint"))?,
                            );
                        }
                    }
                    _ => return Err(self.err("unknown escape sequence")),
                },
                _ => unreachable!(),
            }
        }
    }

    fn array(&mut self, depth: usize) -> io::Result<Json> {
        self.next()?;
        let mut items = Vec::new();
        self.ws();
        if self.peek() == Some(b']') {
            self.i += 1;
            return Ok(Json::Arr(items));
        }
        loop {
            items.push(self.value(depth)?);
            self.ws();
            match self.next()? {
                b',' => {}
                b']' => return Ok(Json::Arr(items)),
                _ => return Err(self.err("expected ',' or ']'")),
            }
        }
    }

    fn object(&mut self, depth: usize) -> io::Result<Json> {
        self.next()?;
        let mut entries = Vec::new();
        self.ws();
        if self.peek() == Some(b'}') {
            self.i += 1;
            return Ok(Json::Obj(entries));
        }
        loop {
            self.ws();
            let key = self.string()?;
            self.ws();
            if self.next()? != b':' {
                return Err(self.err("expected ':'"));
            }
            let val = self.value(depth)?;
            entries.push((key, val));
            self.ws();
            match self.next()? {
                b',' => {}
                b'}' => return Ok(Json::Obj(entries)),
                _ => return Err(self.err("expected ',' or '}'")),
            }
        }
    }
}
