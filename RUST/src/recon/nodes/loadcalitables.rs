use std::fs;
use std::path::{Path, PathBuf};

use log::{error, info, warn};
use serde_json::{Map, Value};

use crate::recon::{Prmflow, Protocol, Status};
use crate::IO::bindata::loaddata;

/// Load calibration tables. MATLAB: recon/nodes/loadcalitables.m
pub fn loadcalitables(prmflow: &mut Prmflow, status: &mut Status) {
    info!("[loadcalitables] hit");

    let corrpath = resolve_corrpath(prmflow);
    let corrext = if prmflow.system.corrext.is_empty() {
        ".corr".to_string()
    } else {
        prmflow.system.corrext.clone()
    };
    info!("[loadcalitables] corrpath {}, IOstandard {}", corrpath, prmflow.iostandard);

    // detector
    let mut detcorrfile = String::new();
    if !prmflow.system.filematchrule.is_empty() {
        detcorrfile = corrcouplerule(
            &prmflow.protocol,
            &corrpath,
            &prmflow.system.filematchrule,
            "detector",
            &corrext,
        );
    }
    if detcorrfile.is_empty() {
        detcorrfile = prmflow.system.detector_corr.clone();
    }
    prmflow.system.detector_corr = detcorrfile.clone();

    if detcorrfile.is_empty() {
        warn!("[loadcalitables] detector corr file was not found");
        prmflow.system.detector = Value::Object(Map::new());
    } else {
        match loaddata(&detcorrfile, &prmflow.iostandard, Some("detector")) {
            Ok(detector) => {
                info!(
                    "[loadcalitables] detector {} Npixel={} Nslice={}",
                    detcorrfile,
                    detector.get("Npixel").and_then(|v| v.as_i64()).unwrap_or(0),
                    detector.get("Nslice").and_then(|v| v.as_i64()).unwrap_or(0)
                );
                prmflow.system.detector = detector;
            }
            Err(err) => {
                error!("[loadcalitables] failed to load detector {}: {}", detcorrfile, err);
                status.jobdone = 0;
                status.errorcode = 111;
                status.errormessage = format!("Failed to load detector corr {}", detcorrfile);
                return;
            }
        }
    }

    // node tables, keyed by pipeline nodename
    let nodes: Vec<(String, String)> = status
        .pipeline
        .nodes
        .iter()
        .map(|node| (node.nodename.clone(), node.nodename_cfg.clone()))
        .collect();

    for (nodename, nodename_cfg) in nodes {
        if nodename == "NULL" {
            continue;
        }
        let corrnodename = nodename
            .split('_')
            .next()
            .unwrap_or(&nodename)
            .to_ascii_lowercase();

        let mut corrfile = pipe_corr_path(status, &nodename_cfg);
        if corrfile.is_empty() && !prmflow.system.filematchrule.is_empty() {
            corrfile = corrcouplerule(
                &prmflow.protocol,
                &corrpath,
                &prmflow.system.filematchrule,
                &corrnodename,
                &corrext,
            );
        }
        if corrfile.is_empty() {
            // nodes without a corr table are normal, e.g. Log2 / Reference / Rebin
            continue;
        }
        if !Path::new(&corrfile).is_file() {
            warn!(
                "[loadcalitables] Not found the calibration table of recon node: {} ({})",
                nodename, corrfile
            );
            continue;
        }

        match loaddata(&corrfile, &prmflow.iostandard, Some(&corrnodename)) {
            Ok(mut table) => {
                if let Some(obj) = table.as_object_mut() {
                    obj.insert("filename".to_string(), Value::String(corrfile.clone()));
                }
                info!("[loadcalitables] {} <- {}", nodename, corrfile);
                prmflow.corrtable.insert(nodename, table);
            }
            Err(err) => {
                error!(
                    "[loadcalitables] failed to load {} for node {}: {}",
                    corrfile, nodename, err
                );
                status.jobdone = 0;
                status.errorcode = 111;
                status.errormessage = format!("Failed to load corr table of {}", nodename);
                return;
            }
        }
    }

    status.jobdone = 1;
}

fn resolve_corrpath(prmflow: &Prmflow) -> String {
    if !prmflow.corrpath.is_empty() {
        return prmflow.corrpath.clone();
    }
    if !prmflow.system.corrpath.is_empty() {
        return prmflow.system.corrpath.clone();
    }
    Path::new(&prmflow.protocol.rawdata)
        .parent()
        .map(|p| p.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn pipe_corr_path(status: &Status, nodename_cfg: &str) -> String {
    let Some(pipe) = status.reconcfg.get("pipe").and_then(|v| v.as_object()) else {
        return String::new();
    };
    let Some(node) = pipe.get(nodename_cfg).or_else(|| {
        pipe.iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(nodename_cfg))
            .map(|(_, v)| v)
    }) else {
        return String::new();
    };
    match node {
        Value::String(s) => {
            if s.to_ascii_lowercase().ends_with(".corr") {
                s.clone()
            } else {
                String::new()
            }
        }
        Value::Object(obj) => obj
            .get("corr")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string(),
        _ => String::new(),
    }
}

fn corrcouplerule(
    protocol: &Protocol,
    corrpath: &str,
    filematchrule: &Map<String, Value>,
    corrname: &str,
    fileext: &str,
) -> String {
    let path = Path::new(corrpath);
    if path.is_file() {
        return corrpath.to_string();
    }
    if !path.is_dir() {
        warn!("[loadcalitables] corrpath is not a folder: {}", corrpath);
        return String::new();
    }

    let rules = matchrule_root(filematchrule);
    let tags = corr_tags(rules, corrname);

    let ext = fileext.trim_start_matches('.').to_ascii_lowercase();
    let mut best: Option<(i32, PathBuf)> = None;
    let entries = match fs::read_dir(path) {
        Ok(e) => e,
        Err(err) => {
            warn!("[loadcalitables] can not read corrpath {}: {}", corrpath, err);
            return String::new();
        }
    };

    for entry in entries.flatten() {
        let filepath = entry.path();
        if !filepath.is_file() {
            continue;
        }
        let Some(ext_ok) = filepath.extension().and_then(|s| s.to_str()) else {
            continue;
        };
        if !ext_ok.eq_ignore_ascii_case(&ext) {
            continue;
        }
        let Some(stem) = filepath.file_stem().and_then(|s| s.to_str()) else {
            continue;
        };
        let nametags: Vec<&str> = stem.split('_').collect();
        if nametags
            .first()
            .map(|t| !t.eq_ignore_ascii_case(corrname))
            .unwrap_or(true)
        {
            continue;
        }

        let score = 0i32;
        let mut matched = true;
        for tag in &tags {
            let protocoltag = protocol2nametag(protocol, tag);
            if !nametags.iter().any(|t| tag_match(t, &protocoltag, tag)) {
                matched = false;
                break;
            }
        }
        if !matched {
            continue;
        }
        let replace = match &best {
            None => true,
            Some((best_score, _)) => score < *best_score,
        };
        if replace {
            best = Some((score, filepath));
        }
    }

    best.map(|(_, p)| p.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn matchrule_root(filematchrule: &Map<String, Value>) -> &Map<String, Value> {
    if let Some(inner) = filematchrule
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case("corrcouple"))
        .and_then(|(_, v)| v.as_object())
    {
        inner
    } else {
        filematchrule
    }
}

fn corr_tags(rules: &Map<String, Value>, corrname: &str) -> Vec<String> {
    let Some((_, rule)) = rules.iter().find(|(k, _)| k.eq_ignore_ascii_case(corrname)) else {
        return Vec::new();
    };
    match rule {
        Value::Object(obj) => obj.keys().cloned().collect(),
        _ => Vec::new(),
    }
}

fn protocol2nametag(protocol: &Protocol, tag: &str) -> String {
    match tag.to_ascii_lowercase().as_str() {
        "kv" => format!("{}KV", protocol.KV),
        "ma" => format!("{}mA", protocol.mA),
        "collimator" => protocol.collimator.clone(),
        "scan" => protocol.scan.clone(),
        "bowtie" => protocol.bowtie.to_string(),
        "focalsize" => protocol.focalsize.to_string(),
        "focalspot" => protocol.focalspot.to_string(),
        "rotationspeed" => format!("{:.2}sec", protocol.rotationspeed),
        other => other.to_string(),
    }
}

fn tag_match(filenametag: &str, protocoltag: &str, tagname: &str) -> bool {
    match tagname.to_ascii_lowercase().as_str() {
        "kv" | "ma" => filenametag.eq_ignore_ascii_case(protocoltag)
            || filenametag.to_ascii_lowercase().contains(&protocoltag.to_ascii_lowercase()),
        _ => filenametag.eq_ignore_ascii_case(protocoltag),
    }
}
