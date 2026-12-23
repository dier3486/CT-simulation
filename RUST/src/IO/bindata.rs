use std::error::Error;
use std::fs;
use std::path::Path;

use log::error;
use serde_json::{Map, Number, Value};

use crate::recon::n32;
use crate::IO::config;

const CFG_EXTS: [&str; 3] = [".json", ".xml", ".mat"];
const META_KEYS: [&str; 6] = ["offset", "class", "size", "number", "referencecfg", "repeat"];

/// Load a calibration / binary data file. Current engineering path supports `.corr`.
pub fn loaddata(datafile: &str, iostandard: &str, corrname: Option<&str>) -> Result<Value, Box<dyn Error>> {
    let path = Path::new(datafile);
    if !path.is_file() {
        return Err(format!("Not found file {}", datafile).into());
    }
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "corr" => load_corr(datafile, iostandard, corrname),
        "json" => config::readcfgfile(&datafile.to_string()),
        other => Err(format!("Unsupported file ext '.{}' for {}", other, datafile).into()),
    }
}

fn load_corr(datafile: &str, iostandard: &str, _corrname: Option<&str>) -> Result<Value, Box<dyn Error>> {
    let cfgfile = cfgmatchrule(datafile, iostandard)?;
    let cfg = config::readcfgfile(&cfgfile)?;
    let bincfg = unwrap_bincfg(&cfg)?;
    let bytes = fs::read(datafile)?;
    // .corr size is the file length, number is 1
    let mut table = sparsepack(&bytes, bincfg, bytes.len(), 1, 0)?;
    if let Some(obj) = table.as_object_mut() {
        obj.insert("filename".to_string(), Value::String(datafile.to_string()));
    }
    Ok(table)
}

/// MATLAB cfgmatchrule: pick the IOstandard JSON for a `.corr` file.
pub fn cfgmatchrule(targetfile: &str, cfgpath: &str) -> Result<String, Box<dyn Error>> {
    let path = Path::new(targetfile);
    let filename = path
        .file_stem()
        .and_then(|s| s.to_str())
        .ok_or_else(|| format!("Illegal file name {}", targetfile))?;
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let keys: Vec<&str> = filename.split('_').collect();
    let versionflag = version_from_keys(&keys).unwrap_or_else(|| "v1.0".to_string());

    let cfg_stem = match ext.as_str() {
        "corr" => {
            let corrname = keys.first().copied().unwrap_or(filename);
            format!("{}_corr_{}", corrname, versionflag)
        }
        "raw" => format!("rawdata_{}", versionflag),
        "bin" => {
            if keys.first().map(|s| s.eq_ignore_ascii_case("dataflow")).unwrap_or(false) && keys.len() > 1 {
                format!("dataflow_{}_{}", keys[1], versionflag)
            } else {
                format!("{}_{}", keys.first().copied().unwrap_or(filename), versionflag)
            }
        }
        _ => {
            return Ok(targetfile.to_string());
        }
    };

    let found = fillupext(Path::new(cfgpath), &cfg_stem.as_str())?;
    Ok(found)
}

fn version_from_keys(keys: &[&str]) -> Option<String> {
    let last = keys.last()?;
    if last.len() >= 2 && last.starts_with('v') {
        let rest = &last[1..];
        if rest.chars().all(|c| c.is_ascii_digit() || c == '.') {
            // MATLAB keeps '^v\d+\.\d+'
            let mut parts = last.split('.');
            let major = parts.next()?;
            let minor = parts.next()?;
            return Some(format!("{}.{}", major, minor));
        }
    }
    None
}

fn fillupext(cfgpath: &Path, stem: &str) -> Result<String, Box<dyn Error>> {
    for ext in CFG_EXTS {
        let candidate = cfgpath.join(format!("{}{}", stem, ext));
        if candidate.is_file() {
            return Ok(candidate.to_string_lossy().into_owned());
        }
        // Windows: IOstandard names are lowercase, corr names may be Air_corr_v1.0
        if let Some(found) = find_ignore_case(cfgpath, &format!("{}{}", stem, ext)) {
            return Ok(found);
        }
    }
    Err(format!(
        "Can not open the cfgfile {} in {}",
        stem,
        cfgpath.display()
    )
    .into())
}

fn find_ignore_case(dir: &Path, filename: &str) -> Option<String> {
    let entries = fs::read_dir(dir).ok()?;
    for entry in entries.flatten() {
        if entry
            .file_name()
            .to_str()
            .map(|name| name.eq_ignore_ascii_case(filename))
            .unwrap_or(false)
        {
            return Some(entry.path().to_string_lossy().into_owned());
        }
    }
    None
}

pub(crate) fn unwrap_bincfg(cfg: &Value) -> Result<&Map<String, Value>, Box<dyn Error>> {
    let obj = cfg
        .as_object()
        .ok_or("IOstandard cfg is not an object")?;
    if obj.get("class").and_then(|v| v.as_str()).map(|s| s.eq_ignore_ascii_case("struct")).unwrap_or(false)
        || obj.contains_key("offset")
    {
        return Ok(obj);
    }
    // { "air": { "class": "Struct", ... } }
    if obj.len() == 1 {
        if let Some((_, inner)) = obj.iter().next() {
            if let Some(inner_obj) = inner.as_object() {
                return Ok(inner_obj);
            }
        }
    }
    Ok(obj)
}

/// Known-size sparsepack. `size` and `number` are inputs.
/// For `.corr`, size is the file length and number is 1.
pub fn sparsepack(
    bytes: &[u8],
    bincfg: &Map<String, Value>,
    size: usize,
    number: usize,
    skip: usize,
) -> Result<Value, Box<dyn Error>> {
    if size == 0 {
        return Err("sparsepack size is 0".into());
    }
    if number == 0 {
        return Ok(Value::Array(Vec::new()));
    }
    let start = skip.saturating_mul(size);
    if start >= bytes.len() {
        return Err("sparsepack skip is beyond the data".into());
    }

    let mut records = Vec::with_capacity(number);
    for i in 0..number {
        let offset = start + i * size;
        if offset >= bytes.len() {
            break;
        }
        let end = (offset + size).min(bytes.len());
        let record = unpack_struct(bytes, bincfg, offset, end)?;
        records.push(record);
    }

    if number == 1 {
        Ok(records.into_iter().next().unwrap_or(Value::Object(Map::new())))
    } else {
        Ok(Value::Array(records))
    }
}

fn unpack_struct(
    bytes: &[u8],
    bincfg: &Map<String, Value>,
    rec_offset: usize,
    rec_end: usize,
) -> Result<Value, Box<dyn Error>> {
    let mut out = Map::new();
    let mut running = 0usize;

    for (field, cfg) in bincfg {
        if META_KEYS.iter().any(|k| field.eq_ignore_ascii_case(k)) {
            continue;
        }
        let Some(fcfg) = cfg.as_object() else {
            continue;
        };
        let class = fcfg
            .get("class")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        if class.eq_ignore_ascii_case("struct") {
            // nested Struct can wait
            continue;
        }

        let field_size = decode_cfg_number(fcfg.get("size"), &out, "size", field)?;
        let field_number = decode_cfg_number(fcfg.get("number"), &out, "number", field)?;
        let field_offset = match fcfg.get("offset") {
            None | Some(Value::Null) => running,
            Some(v) if is_empty_cfg_number(v) => running,
            Some(v) => {
                let n = decode_value_number(v, &out, "offset", field)?;
                if n < 0 {
                    error!("[sparsepack] field {} offset is negative: {}", field, n);
                    return Err(format!("negative offset of field {}", field).into());
                }
                n as usize
            }
        };

        if field_number < 0 || field_size < 0 {
            error!(
                "[sparsepack] field {} has negative size/number: size {}, number {}",
                field, field_size, field_number
            );
            return Err(format!("illegal size/number of field {}", field).into());
        }

        let nbytes = (field_size as usize).saturating_mul(field_number as usize);
        let abs_off = rec_offset + field_offset as usize;
        if field_number == 0 || nbytes == 0 {
            out.insert(field.clone(), empty_value(&class, field_number as usize));
            running = field_offset as usize + nbytes;
            continue;
        }
        if abs_off + nbytes > rec_end || abs_off + nbytes > bytes.len() {
            error!(
                "[sparsepack] field {} exceeds record: offset {}, bytes {}, record end {}",
                field, abs_off, nbytes, rec_end
            );
            return Err(format!("field {} exceeds the binary record", field).into());
        }

        let value = read_field(bytes, abs_off, &class, field_size as usize, field_number as usize)?;
        out.insert(field.clone(), value);
        running = field_offset as usize + nbytes;
    }

    Ok(Value::Object(out))
}

fn empty_value(class: &str, number: usize) -> Value {
    if number <= 1 && !class.eq_ignore_ascii_case("char") {
        match class.to_ascii_lowercase().as_str() {
            "logical" => Value::Bool(false),
            "single" | "double" => json_f64(0.0),
            _ => Value::Number(0.into()),
        }
    } else if class.eq_ignore_ascii_case("char") {
        Value::String(String::new())
    } else {
        Value::Array(Vec::new())
    }
}

fn read_field(
    bytes: &[u8],
    offset: usize,
    class: &str,
    size: usize,
    number: usize,
) -> Result<Value, Box<dyn Error>> {
    let class_l = class.to_ascii_lowercase();
    let mut values = Vec::with_capacity(number);
    for i in 0..number {
        let off = offset + i * size;
        let item = read_one(bytes, off, &class_l, size)?;
        values.push(item);
    }
    if class_l == "char" {
        let s: String = values
            .iter()
            .filter_map(|v| v.as_u64().map(|n| n as u8 as char))
            .collect::<String>()
            .trim_end_matches('\0')
            .to_string();
        return Ok(Value::String(s));
    }
    if number == 1 {
        Ok(values.into_iter().next().unwrap())
    } else {
        Ok(Value::Array(values))
    }
}

fn read_one(bytes: &[u8], offset: usize, class: &str, size: usize) -> Result<Value, Box<dyn Error>> {
    let end = offset + size;
    if end > bytes.len() {
        return Err("read beyond binary data".into());
    }
    let slice = &bytes[offset..end];
    match class {
        "uint8" | "uchar" => Ok(Value::Number(slice[0].into())),
        "int8" => Ok(Value::Number((slice[0] as i8 as i64).into())),
        "uint16" => Ok(Value::Number(u16::from_le_bytes(slice.try_into()?).into())),
        "int16" => Ok(Value::Number(i16::from_le_bytes(slice.try_into()?).into())),
        "uint32" => Ok(Value::Number(u32::from_le_bytes(slice.try_into()?).into())),
        "int32" => Ok(Value::Number(i32::from_le_bytes(slice.try_into()?).into())),
        "uint64" => Ok(Value::Number(u64::from_le_bytes(slice.try_into()?).into())),
        "int64" => Ok(Value::Number(i64::from_le_bytes(slice.try_into()?).into())),
        "single" => {
            let v = f32::from_le_bytes(slice.try_into()?);
            Ok(json_f64(v as f64))
        }
        "double" => {
            let v = f64::from_le_bytes(slice.try_into()?);
            Ok(json_f64(v))
        }
        "logical" => Ok(Value::Bool(slice[0] != 0)),
        "char" => Ok(Value::Number(slice[0].into())),
        "uint24" => {
            let v = (slice[0] as u32) | ((slice[1] as u32) << 8) | ((slice[2] as u32) << 16);
            Ok(Value::Number(v.into()))
        }
        other => Err(format!("unsupported binary class {}", other).into()),
    }
}

fn json_f64(v: f64) -> Value {
    Number::from_f64(v)
        .map(Value::Number)
        .unwrap_or(Value::Null)
}

fn is_empty_cfg_number(v: &Value) -> bool {
    match v {
        Value::Null => true,
        Value::String(s) => {
            let t = s.trim();
            t.is_empty() || t == "[]"
        }
        Value::Array(a) => a.is_empty(),
        _ => false,
    }
}

fn decode_cfg_number(
    src: Option<&Value>,
    current: &Map<String, Value>,
    what: &str,
    field: &str,
) -> Result<i64, Box<dyn Error>> {
    match src {
        None | Some(Value::Null) => Ok(1),
        Some(v) if is_empty_cfg_number(v) => Ok(1),
        Some(v) => decode_value_number(v, current, what, field),
    }
}

fn decode_value_number(
    src: &Value,
    current: &Map<String, Value>,
    what: &str,
    field: &str,
) -> Result<i64, Box<dyn Error>> {
    match src {
        Value::Number(n) => number_to_i64(n, what, field),
        Value::String(s) => eval_expr(s, current).map_err(|e| {
            error!("[sparsepack] field {} {} '{}': {}", field, what, s, e);
            e.into()
        }),
        Value::Bool(_b) => {
            error!(
                "[sparsepack] field {} {} is bool, operators support integers and n32 only",
                field, what
            );
            Err(format!("non-integer {} of field {}", what, field).into())
        }
        other => {
            error!(
                "[sparsepack] field {} {} has illegal class {:?}, operators support integers and n32 only",
                field, what, other
            );
            Err(format!("illegal {} of field {}", what, field).into())
        }
    }
}

fn number_to_i64(n: &Number, what: &str, field: &str) -> Result<i64, Box<dyn Error>> {
    if let Some(i) = n.as_i64() {
        return Ok(i);
    }
    if let Some(u) = n.as_u64() {
        if u <= i64::MAX as u64 {
            return Ok(u as i64);
        }
    }
    if let Some(f) = n.as_f64() {
        if f.is_finite() && f.fract() == 0.0 && f >= i64::MIN as f64 && f <= i64::MAX as f64 {
            return Ok(f as i64);
        }
    }
    error!(
        "[sparsepack] field {} {} is not an integer/n32: {}",
        field, what, n
    );
    Err(format!("non-integer {} of field {}", what, field).into())
}

/// Evaluate IOstandard expressions such as `$.Npixel*$.Nslice*3`.
/// MATLAB index forms like `$(1)` are ignored; a vector uses its first element.
/// Operators accept integers and n32 only.
pub fn eval_expr(expr: &str, current: &Map<String, Value>) -> Result<i64, String> {
    let expr = strip_matlab_casts(expr);
    let mut parser = ExprParser {
        chars: expr.chars().collect(),
        pos: 0,
        current,
    };
    let value = parser.parse_expr()?;
    parser.skip_ws();
    if parser.pos != parser.chars.len() {
        return Err(format!("unexpected trailing text in '{}'", expr));
    }
    n32_to_i64(value)
}

fn strip_matlab_casts(expr: &str) -> String {
    let mut out = expr.to_string();
    for cast in ["int32", "uint32", "int16", "uint16", "int8", "uint8", "double", "single"] {
        out = out.replace(&format!("{}(", cast), "(");
    }
    out
}

fn n32_to_i64(v: n32) -> Result<i64, String> {
    if let Some(i) = v.get() {
        Ok(i as i64)
    } else {
        Err(format!("expression result is not a finite integer: {}", v))
    }
}

struct ExprParser<'a> {
    chars: Vec<char>,
    pos: usize,
    current: &'a Map<String, Value>,
}

impl<'a> ExprParser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.chars.len() && self.chars[self.pos].is_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> Option<char> {
        self.skip_ws();
        self.chars.get(self.pos).copied()
    }

    fn bump(&mut self) -> Option<char> {
        self.skip_ws();
        if self.pos < self.chars.len() {
            let c = self.chars[self.pos];
            self.pos += 1;
            Some(c)
        } else {
            None
        }
    }

    fn parse_expr(&mut self) -> Result<n32, String> {
        let mut left = self.parse_term()?;
        loop {
            match self.peek() {
                Some('+') => {
                    self.bump();
                    left = left + self.parse_term()?;
                }
                Some('-') => {
                    self.bump();
                    left = left - self.parse_term()?;
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_term(&mut self) -> Result<n32, String> {
        let mut left = self.parse_factor()?;
        loop {
            match self.peek() {
                Some('*') => {
                    self.bump();
                    left = left * self.parse_factor()?;
                }
                Some('/') => {
                    self.bump();
                    let right = self.parse_factor()?;
                    if right.is_zero() {
                        error!("[sparsepack] division by zero");
                        return Err("division by zero".to_string());
                    }
                    if let (Some(a), Some(b)) = (left.get(), right.get()) {
                        if a % b != 0 {
                            error!(
                                "[sparsepack] integer division {}/{} has a remainder; operators support integers and n32 only",
                                a, b
                            );
                            return Err(format!("non-integer division {}/{}", a, b));
                        }
                    }
                    left = left / right;
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_factor(&mut self) -> Result<n32, String> {
        match self.peek() {
            Some('+') => {
                self.bump();
                self.parse_factor()
            }
            Some('-') => {
                self.bump();
                Ok(-self.parse_factor()?)
            }
            Some('(') => {
                self.bump();
                let v = self.parse_expr()?;
                match self.bump() {
                    Some(')') => Ok(v),
                    _ => Err("missing ')' in expression".to_string()),
                }
            }
            Some('$') => self.parse_field(),
            Some(c) if c.is_ascii_digit() => self.parse_number(),
            Some(c) => Err(format!("unexpected '{}' in expression", c)),
            None => Err("unexpected end of expression".to_string()),
        }
    }

    fn parse_number(&mut self) -> Result<n32, String> {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.chars.len() && self.chars[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        if self.pos < self.chars.len() && self.chars[self.pos] == '.' {
            error!("[sparsepack] float literal in expression; operators support integers and n32 only");
            return Err("float literal is not supported".to_string());
        }
        let s: String = self.chars[start..self.pos].iter().collect();
        let n: i32 = s
            .parse()
            .map_err(|_| format!("illegal integer '{}'", s))?;
        Ok(n32::new(n))
    }

    fn parse_field(&mut self) -> Result<n32, String> {
        // $  or $(1)  then .Field
        self.bump(); // '$'
        if self.peek() == Some('(') {
            // ignore MATLAB index, always visit the first element
            self.bump();
            while let Some(c) = self.peek() {
                self.bump();
                if c == ')' {
                    break;
                }
            }
        } else if self.peek() == Some('$') || self.peek() == Some('^') {
            // $$ / $^ can wait; treat as current
            self.bump();
        }
        match self.bump() {
            Some('.') => {}
            _ => return Err("expected '.$field' after '$'".to_string()),
        }
        let start = self.pos;
        while self.pos < self.chars.len() {
            let c = self.chars[self.pos];
            if c.is_ascii_alphanumeric() || c == '_' {
                self.pos += 1;
            } else {
                break;
            }
        }
        if start == self.pos {
            return Err("missing field name after '$.'".to_string());
        }
        let name: String = self.chars[start..self.pos].iter().collect();
        let value = self
            .current
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(&name))
            .map(|(_, v)| v)
            .ok_or_else(|| format!("field '{}' is not available yet", name))?;
        value_to_n32(value, &name)
    }
}

fn value_to_n32(value: &Value, name: &str) -> Result<n32, String> {
    let v = match value {
        Value::Array(arr) => arr.first().ok_or_else(|| format!("field '{}' is an empty vector", name))?,
        other => other,
    };
    match v {
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                if i >= i32::MIN as i64 && i <= i32::MAX as i64 {
                    return Ok(n32::new(i as i32));
                }
            }
            if let Some(u) = n.as_u64() {
                if u <= i32::MAX as u64 {
                    return Ok(n32::new(u as i32));
                }
            }
            if let Some(f) = n.as_f64() {
                if f.is_finite() && f.fract() == 0.0 && f >= i32::MIN as f64 && f <= i32::MAX as f64 {
                    return Ok(n32::new(f as i32));
                }
            }
            error!(
                "[sparsepack] field '{}' is not an integer/n32: {}",
                name, n
            );
            Err(format!("field '{}' is not an integer/n32", name))
        }
        Value::Bool(_) | Value::String(_) | Value::Object(_) | Value::Array(_) | Value::Null => {
            error!(
                "[sparsepack] field '{}' is not an integer/n32; operators support integers and n32 only",
                name
            );
            Err(format!("field '{}' is not an integer/n32", name))
        }
    }
}

/// One packed raw view after IOstandard unpack.
pub struct UnpackedRawView {
    pub header: Map<String, Value>,
    pub rawdata: Vec<f32>,
}

/// Unpack `nview` packed records. Nested Struct fields are skipped; `RawData` is returned as f32.
pub fn unpack_raw_views(
    bytes: &[u8],
    bincfg: &Map<String, Value>,
    viewbytes: usize,
    nview: usize,
) -> Result<Vec<UnpackedRawView>, Box<dyn Error>> {
    if viewbytes == 0 {
        return Err("raw view size is 0".into());
    }
    let mut views = Vec::with_capacity(nview);
    for i in 0..nview {
        let offset = i.saturating_mul(viewbytes);
        if offset + viewbytes > bytes.len() {
            break;
        }
        views.push(unpack_raw_record(bytes, bincfg, offset, offset + viewbytes)?);
    }
    Ok(views)
}

fn unpack_raw_record(
    bytes: &[u8],
    bincfg: &Map<String, Value>,
    rec_offset: usize,
    rec_end: usize,
) -> Result<UnpackedRawView, Box<dyn Error>> {
    let mut header = Map::new();
    let mut rawdata = Vec::new();
    let mut running = 0usize;

    for (field, cfg) in bincfg {
        if META_KEYS.iter().any(|k| field.eq_ignore_ascii_case(k)) {
            continue;
        }
        let Some(fcfg) = cfg.as_object() else {
            continue;
        };
        let class_cfg = fcfg
            .get("class")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        if class_cfg.eq_ignore_ascii_case("struct") {
            continue;
        }

        let field_size = decode_cfg_number(fcfg.get("size"), &header, "size", field)?;
        let field_number = decode_cfg_number(fcfg.get("number"), &header, "number", field)?;
        let field_offset = match fcfg.get("offset") {
            None | Some(Value::Null) => running,
            Some(v) if is_empty_cfg_number(v) => running,
            Some(v) => {
                let n = decode_value_number(v, &header, "offset", field)?;
                if n < 0 {
                    return Err(format!("negative offset of field {}", field).into());
                }
                n as usize
            }
        };
        if field_number < 0 || field_size < 0 {
            return Err(format!("illegal size/number of field {}", field).into());
        }

        let nbytes = (field_size as usize).saturating_mul(field_number as usize);
        let abs_off = rec_offset + field_offset;
        running = field_offset + nbytes;
        if field_number == 0 || nbytes == 0 {
            header.insert(field.clone(), empty_value(&class_cfg, field_number as usize));
            continue;
        }
        if abs_off + nbytes > rec_end || abs_off + nbytes > bytes.len() {
            return Err(format!("field {} exceeds the binary record", field).into());
        }

        let class = resolve_field_class(&class_cfg, &header);
        if field.eq_ignore_ascii_case("RawData") {
            rawdata = read_rawdata_f32(
                bytes,
                abs_off,
                &class,
                field_size as usize,
                field_number as usize,
            )?;
            header.insert(
                field.clone(),
                Value::Number((field_number as u64).into()),
            );
        } else {
            let value = read_field(bytes, abs_off, &class, field_size as usize, field_number as usize)?;
            header.insert(field.clone(), value);
        }
    }

    Ok(UnpackedRawView { header, rawdata })
}

fn resolve_field_class(class: &str, header: &Map<String, Value>) -> String {
    let trimmed = class.trim();
    if trimmed.starts_with('[') {
        let bpp = header
            .get("bytes_per_pixel")
            .and_then(|v| v.as_u64().or_else(|| v.as_i64().map(|n| n.max(0) as u64)))
            .unwrap_or(0);
        if bpp > 0 {
            return format!("uint{}", bpp * 8);
        }
    }
    trimmed.to_string()
}

fn read_rawdata_f32(
    bytes: &[u8],
    offset: usize,
    class: &str,
    size: usize,
    number: usize,
) -> Result<Vec<f32>, Box<dyn Error>> {
    let class_l = class.to_ascii_lowercase();
    let mut out = Vec::with_capacity(number);
    for i in 0..number {
        let off = offset + i * size;
        let value = match class_l.as_str() {
            "uint24" => {
                let end = off + 3;
                if end > bytes.len() {
                    return Err("read beyond binary data".into());
                }
                let slice = &bytes[off..end];
                ((slice[0] as u32) | ((slice[1] as u32) << 8) | ((slice[2] as u32) << 16)) as f32
            }
            "single" => {
                let end = off + 4;
                if end > bytes.len() {
                    return Err("read beyond binary data".into());
                }
                f32::from_le_bytes(bytes[off..end].try_into()?)
            }
            _ => read_one(bytes, off, &class_l, size)?
                .as_f64()
                .or_else(|| read_one(bytes, off, &class_l, size).ok().and_then(|v| v.as_u64().map(|n| n as f64)))
                .or_else(|| read_one(bytes, off, &class_l, size).ok().and_then(|v| v.as_i64().map(|n| n as f64)))
                .unwrap_or(0.0) as f32,
        };
        out.push(value);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eval_air_position_expr() {
        let mut current = Map::new();
        current.insert("Npixel".into(), Value::Number(592.into()));
        current.insert("Nslice".into(), Value::Number(32.into()));
        let n = eval_expr("$.Npixel*$.Nslice*3", &current).unwrap();
        assert_eq!(n, 592 * 32 * 3);
    }

    #[test]
    fn eval_ignores_matlab_index() {
        let mut current = Map::new();
        current.insert("RawDataSize".into(), Value::Number(56832.into()));
        let n = eval_expr("$(1).RawDataSize/3", &current).unwrap();
        assert_eq!(n, 18944);
    }

    #[test]
    fn load_wuying_detector_and_air() {
        let iostandard = r"D:\DigitalBay\WuYing\IOstandard";
        let detector = r"D:\DigitalBay\WuYing\Data\20250306\cali\Detector_v1.0.corr";
        let air = r"D:\DigitalBay\WuYing\Data\20250306\cali\Air_160KV_32x1.5_0.41sec_CTxihu_v1.0.corr";
        if !Path::new(detector).is_file() || !Path::new(air).is_file() {
            return;
        }
        let det = loaddata(detector, iostandard, Some("detector")).unwrap();
        assert_eq!(det["Npixel"], 592);
        assert_eq!(det["Nslice"], 32);
        assert_eq!(det["SID"].as_f64().unwrap() as i32, 526);
        assert_eq!(det["position"].as_array().unwrap().len(), 592 * 32 * 3);

        let airv = loaddata(air, iostandard, Some("air")).unwrap();
        assert_eq!(airv["KV"], 160);
        assert_eq!(airv["Npixel"], 592);
        assert_eq!(airv["Nslice"], 32);
        assert_eq!(airv["mainsize"], 227328);
        assert_eq!(airv["main"].as_array().unwrap().len(), 227328);
    }
}
