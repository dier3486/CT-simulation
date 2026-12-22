use std::print;
use std::{error::Error, result};
use std::fs::read_to_string;
// use fancy_regex::Regex;

extern crate serde;
extern crate serde_json;
use serde_json::{json, Value, Map};
use log::error;

use crate::recon::n32;

//// read configure file
pub fn readcfgfile(cfgfile: &String) -> Result<Value, Box<dyn Error>>{
    // read and sparse configure file
    let cfg_str = read_to_string(cfgfile.trim())?;
    match serde_json::from_str(cfg_str.as_str()) {
        Ok(cfg) => Ok(cfg),
        Err(err) => {
            // return the error
            Err(format!("Failed to parse file {}, {}", cfgfile, err).into())
        }
    }
}

//// read a configure file and do sub-configure and cleanpath (sample, very like matlab)
//// This smaple is a simpilied configure process and the real employments could be more flexible and complecated. 
pub fn readcfgfile_sample(cfgfile: &String) -> Result<Value, Box<dyn Error>>{
    // read and sparse configure file
    let mut cfg = readcfgfile(cfgfile)?;
    // cleanpath and subconfigures
    let pathkey = ["configure", "path"];
    let pathkey = iscontain(cfg.clone(), pathkey.to_vec()).unwrap();
    cleanpath2(&mut cfg, pathkey.as_object());
    
    // subconfigure(&mut cfg, pathkey.as_object().unwrap())?;

    Ok(cfg.take())
}

//// to replace the relative pathes $pathname in cfg by cfg[escapepath][pathname],
//// where the escapepath is a str vector, e.g. the ["configure", "path"] for a protocal configre means 
//// protocol[configure][path][pathname], in matlab that is protocol.path.(pathname).
pub fn cleanpath(cfg: &mut Value, escapepath: Vec<&'static str>) {
    cleanpath2(cfg, iscontain(cfg.clone(), escapepath).unwrap().as_object());
}

pub fn cleanpath2(cfg: &mut Value, ppath: Option<&Map<String, Value>>) {
    // the escapepath should be literal static str(s).
    if let Some(ppath) = ppath{
        for (key, value) in ppath {
            let skey = r#"\$"#.to_string() + key;
            let re = fancy_regex::Regex::new(skey.as_str()).unwrap();
            if let Some(rp) = value.as_str() {
                structregexprep(cfg, &re, rp)
            }
        }
    }
    // the mainpath (of matlab) is not suported in RUST codes
    // the bug: \. -> . will not happen in RUST due to we don't call regexp.translate
    // fix bug: \\ -> \
    let re = fancy_regex::Regex::new(r"(?!^)\\+").unwrap();
    // I know the fancy_regex supported lookaround assertions ('?') but the regex not.
    structregexprep(cfg, &re, r"\");
    // I know the "\\" is r"\".
}

//// sub-configure
pub fn subconfigure(cfg: &mut Map<String, Value>, path: &Map<String, Value>) -> Result<(), Box<dyn Error>>{
    //let p: Option<&Map<String, Value>> = Some(ppath);
    // for key in cfg.values_mut() {
    //     subconfigure_with(key, Some(path));
    // }
    for key in  cfg {
        subconfigure_with(key, Some(path))?;
    }
    Ok(())
}

fn subconfigure_with(key: (&String, &mut Value) , path: Option<&Map<String, Value>>) -> Result<(), Box<dyn Error>> {
    let (tag, val) = key;
    match val {
        Value::Object(obj) => {
            // for value in obj.values_mut() {
            //     subconfigure_with(value, path);
            // }
            for obj_key in obj {
                subconfigure_with(obj_key, path)?;
            }
            Ok(())
        }
        Value::Array(arr) => {
            for arr_value in arr {
                subconfigure_with((tag, arr_value), path)?;
            }
            Ok(())
        }
        Value::String(s) => {
            let re = fancy_regex::Regex::new(r"\.json$").unwrap();
            if re.is_match(s).unwrap() {
                //println!("{}", s);
                match readcfgfile(s) {
                    Ok(subcfg) => {
                        // mostly true that we demand subcfg.root should == tag in the configure files
                        if subcfg.as_object().unwrap().contains_key(tag) {
                            *val = subcfg[tag].clone();
                        } else {
                            *val = subcfg.clone();
                        }
                        cleanpath2(val, path);
                        subconfigure_with((tag, val), path)?;
                        //println!("{}", key);
                    }
                    Err(err) => {
                        return Err(err);
                    }
                }
            }
            Ok(())
        }
        _ => {Ok(())}
    }
    //r
}

fn structregexprep(json: &mut Value, re: &fancy_regex::Regex, replaceby: &str) {
    match json {
        Value::Object(obj) => {
            for value in obj.values_mut() {
                structregexprep(value, re, replaceby);
            }
        }
        Value::Array(arr) => {
            for value in arr {
                structregexprep(value, re, replaceby);
            }
        }
        Value::String(s) => {
            *s = re.replace_all(s, replaceby).into_owned();
        }
        _ => {}
    }
}

fn iscontain(p: Value, v: Vec<&'static str>) -> Option<Value> {
    let vc = &mut Contains::new(v);
    iscontain_with(p, vc)
}

fn iscontain_with(p: Value, vc: &mut Contains) -> Option<Value> {
    if let Some(pobj) = p.as_object() {
        match vc.next() {
            Some(key) => {
                if let Some(p) = pobj.get(key) {
                    iscontain_with(p.clone(), vc)
                    //Some(p.clone())
                } else {
                    None
                }
            }
            None => Some(p)
        }
    } else {
        None
    }
}

struct Contains {
    v: Vec<&'static str>,
    pos: usize,
}
impl Contains {
    pub fn new(v: Vec<&'static str>) -> Contains {
        let pos = 0;
        Contains {v, pos}
    }
    pub fn next(&mut self) -> Option<&str> {
        let t = self.v.get(self.pos).cloned();
        if t.is_some() {self.pos += 1};
        t
    }   
}

fn as_f32(v: &Value) -> Option<f32> {
    if let Some(n) = v.as_f64() {
        return Some(n as f32);
    }
    match v.as_str()?.to_lowercase().as_str() {
        "nan" => Some(f32::NAN),
        "inf" => Some(f32::INFINITY),
        "-inf" => Some(f32::NEG_INFINITY),
        _ => None,
    }
}

fn as_xyz(v: &Value) -> Option<(f32, f32, f32)> {
    let a = v.as_array()?;
    if a.len() != 3 {
        return None;
    }
    Some((as_f32(&a[0])?, as_f32(&a[1])?, as_f32(&a[2])?))
}

pub trait JsonMapExt {
    fn contains_key_ignore_case(&self, key: &str) -> bool;
    fn get_ignore_case(&self, key: &str) -> Option<&Value>;

    fn copy_object_field(&self, key: &str, dest: &mut Map<String, Value>, prefix: Option<&str>) -> bool {
        // no defualt value for an object
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_object()) {
            *dest = ce.clone();
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(prefix) = prefix {
                error!("{} no {key}.", prefix);
            }
            return true;
        }
    }

    fn copy_usize_field(&self, key: &str, dest: &mut usize, default: Option<usize>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_u64()) {
            *dest = ce as usize;
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_usize2_field(&self, key: &str, dest: &mut (usize, usize), default: Option<(usize, usize)>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_array()) {
            if ce.len() == 2 {
                if let (Some(a), Some(b)) = (ce[0].as_u64(), ce[1].as_u64()) {
                    *dest = (a as usize, b as usize);
                    return false;
                }
            }
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_f32tuple_field(&self, key: &str, dest: &mut (f32, f32), default: Option<(f32, f32)>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_array()) {
            if ce.len() == 2 {
                if let (Some(a), Some(b)) = (as_f32(&ce[0]), as_f32(&ce[1])) {
                    *dest = (a, b);
                    return false;
                }
            }
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_bool_field(&self, key: &str, dest: &mut bool, default: Option<bool>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_bool()) {
            *dest = ce;
            return false;
        } else if let Some(f) = self.get_ignore_case(key).and_then(|v| v.as_i64()) {
            // omit 0 as false, other as true
            *dest = f != 0_i64;
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_option_bool_field(&self, key: &str, dest: &mut Option<bool>, default: Option<bool>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_bool()) {
            *dest = Some(ce);
            return false;
        } else if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_i64()) {
            *dest = Some(ce != 0);
            return false;
        } else if self.get_ignore_case(key).is_some_and(|v| v.is_null()) {
            *dest = None;
            return false;
        } else if self.contains_key_ignore_case(key) {
            // if let Some(default) = default {*dest = Some(default);}
            // I know the defaulf of the Option is None.
            *dest = default;
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = Some(default);}
            return false;
        }
    }

    fn copy_string_field(&self, key: &str, dest: &mut String, default: Option<String>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_str()) {
            *dest = ce.to_string();
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_i32tuple_field(&self, key: &str, dest: &mut (i32, i32), default: Option<(i32, i32)>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_array()) {
            if ce.len() == 2 {
                if let (Some(a), Some(b)) = (ce[0].as_i64(), ce[1].as_i64()) {
                    *dest = (a as i32, b as i32);
                    return false;
                }
            }
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_i32_field(&self, key: &str, dest: &mut i32, default: Option<i32>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_i64()) {
            *dest = ce as i32;
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_u32_field(&self, key: &str, dest: &mut u32, default: Option<u32>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_u64()) {
            if let Ok(v) = u32::try_from(ce) {
                *dest = v;
                return false;
            }
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_u64_field(&self, key: &str, dest: &mut u64, default: Option<u64>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_u64()) {
            *dest = ce;
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_n32_field(&self, key: &str, dest: &mut n32, default: Option<n32>, prefix: Option<&str>) -> bool {
        if let Some(getkey) = self.get_ignore_case(key) {
            match getkey {
                Value::String(s) => match s.to_lowercase().as_str() {
                    "nan" => {
                        *dest = n32::NAN;
                        false
                    }
                    "inf" => {
                        *dest = n32::INFINITY;
                        false
                    }
                    "-inf" => {
                        *dest = n32::NEG_INFINITY;
                        false
                    }
                    _ => {
                        if let Some(default) = default {*dest = default;}
                        if let Some(prefix) = prefix {
                            error!("{} illegal {key} class.", prefix);
                        }
                        true
                    }
                },
                Value::Number(n) => match n.as_i64() {
                    Some(i) => {
                        *dest = n32::new(i as i32);
                        false
                    }
                    None => {
                        if let Some(default) = default {*dest = default;}
                        if let Some(prefix) = prefix {
                            error!("{} illegal {key} class.", prefix);
                        }
                        true
                    }
                },
                _ => {
                    if let Some(default) = default {*dest = default;}
                    if let Some(prefix) = prefix {
                        error!("{} illegal {key} class.", prefix);
                    }
                    true
                }
            }
        } else {
            if let Some(default) = default {*dest = default;}
            false
        }
    }

    fn copy_f32_field(&self, key: &str, dest: &mut f32, default: Option<f32>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(as_f32) {
            *dest = ce;
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_vecf32_field(&self, key: &str, dest: &mut Vec<f32>, default: Option<Vec<f32>>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_array()) {
            let mut parsed = Vec::with_capacity(ce.len());
            for item in ce {
                if let Some(f) = as_f32(item) {
                    parsed.push(f);
                } else {
                    if let Some(default) = default {*dest = default;}
                    if let Some(prefix) = prefix {
                        error!("{} illegal {key} class.", prefix);
                    }
                    return true;
                }
            }
            dest.append(&mut parsed);
            return false;
        } else if let Some(f) = self.get_ignore_case(key).and_then(as_f32) {
            // it is ok while the value is a number like 1.0 eq [1.0]
            dest.push(f);
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_vecvecf32_field(&self, key: &str, dest: &mut Vec<Vec<f32>>, default: Option<Vec<Vec<f32>>>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_array()) {
            let mut parsed = Vec::with_capacity(ce.len());
            for item in ce {
                if let Some(f) = item.as_array() {
                    let mut row = Vec::with_capacity(f.len());
                    for v in f {
                        if let Some(n) = as_f32(v) {
                            row.push(n);
                        } else {
                            if let Some(default) = default {*dest = default;}
                            if let Some(prefix) = prefix {
                                error!("{} illegal {key} class.", prefix);
                            }
                            return true;
                        }
                    }
                    parsed.push(row);
                } else if let Some(f) = as_f32(item) {
                    parsed.push(vec![f]);
                } else {
                    if let Some(default) = default {*dest = default;}
                    if let Some(prefix) = prefix {
                        error!("{} illegal {key} class.", prefix);
                    }
                    return true;
                }
            }
            dest.append(&mut parsed);
            return false;
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }

    fn copy_vec3f32_field(&self, key: &str, dest: &mut Vec<(f32, f32, f32)>, default: Option<Vec<(f32, f32, f32)>>, prefix: Option<&str>) -> bool {
        if let Some(ce) = self.get_ignore_case(key).and_then(|v| v.as_array()) {
            if ce.first().and_then(|v| v.as_array()).is_some() {
                let mut parsed = Vec::with_capacity(ce.len());
                for item in ce {
                    if let Some(xyz) = as_xyz(item) {
                        parsed.push(xyz);
                    } else {
                        if let Some(default) = default {*dest = default;}
                        if let Some(prefix) = prefix {
                            error!("{} illegal {key} class.", prefix);
                        }
                        return true;
                    }
                }
                dest.append(&mut parsed);
                return false;
            } else if let Some(xyz) = as_xyz(&Value::Array(ce.clone())) {
                dest.push(xyz);
                return false;
            } else {
                if let Some(default) = default {*dest = default;}
                if let Some(prefix) = prefix {
                    error!("{} illegal {key} class.", prefix);
                }
                return true;
            }
        } else if self.contains_key_ignore_case(key) {
            if let Some(default) = default {*dest = default;}
            if let Some(prefix) = prefix {
                error!("{} illegal {key} class.", prefix);
            }
            return true;
        } else {
            if let Some(default) = default {*dest = default;}
            return false;
        }
    }
}

impl JsonMapExt for Map<String, Value> {
    fn contains_key_ignore_case(&self, key: &str) -> bool {
        self.keys().any(|k| k.eq_ignore_ascii_case(key))
    }
    fn get_ignore_case(&self, key: &str) -> Option<&Value> {
        self.iter().find(|(k, _)| k.eq_ignore_ascii_case(key)).map(|(_, v)| v)
    }
}

impl JsonMapExt for Value {
    fn contains_key_ignore_case(&self, key: &str) -> bool {
        self.as_object()
            .map(|m| m.contains_key_ignore_case(key))
            .unwrap_or(false)
    }
    fn get_ignore_case(&self, key: &str) -> Option<&Value> {
        self.as_object()?.get_ignore_case(key)
    }
}