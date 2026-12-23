use log::{error, info, warn};
use regex::Regex;
use serde_json::Value;
use std::f32::consts::PI;
use std::path::Path;
use std::sync::{Arc, Mutex};

use super::super::{n32, CurrentStatus, Dataflow, Prmflow, Protocol, Status, StatusPipeLine, System};
use crate::IO::config::JsonMapExt;
// use crate::recon::pipelinelib::{
//     copy_bool_field, copy_f32_field, copy_f32tuple_field, copy_i32_field, copy_n32_field,
//     copy_object_field, copy_string_field, copy_u64_field, copy_usize2_field, copy_usize_field,
//     copy_vec3f32_field, copy_vecf32_field,
// };

//// reconinitial (NOT version!)
pub fn reconinitial(prmflow: &mut Prmflow, status: &mut Status) {
    // info
    info!("[reconinital] hit");
    // copy the path to prmflow
    prmflow.path = status.path.clone();
    // IOstandard
    if let Some(iostandard) = status.reconcfg.get("IOstandard").and_then(|v| v.as_str()) {
        prmflow.iostandard = iostandard.to_string();
    } else if let Some(iostandard) = status.reconcfg.get("iostandard").and_then(|v| v.as_str()) {
        prmflow.iostandard = iostandard.to_string();
    }
    // corrpath: recon path.corr, later system.corrpath, else rawdata folder
    if let Some(corrpath) = status.path.get("corr").and_then(|v| v.as_str()) {
        prmflow.corrpath = corrpath.to_string();
    }
    // system configure 
    if let Some(system_cfg) = status.reconcfg.get("system") {
        prmflow.system.load_from_json(system_cfg);
    }
    if prmflow.corrpath.is_empty() && !prmflow.system.corrpath.is_empty() {
        prmflow.corrpath = prmflow.system.corrpath.clone();
    }
    // protocol configure 
    if let Some(protocol_cfg) = status.reconcfg.get("protocol") {
        prmflow.protocol.load_from_json(protocol_cfg, &prmflow.system, status);
        // MATLAB copies recon-level rawdata/offset onto protocol.rawdata
        if let Some(rawdata) = status.reconcfg.get("rawdata").and_then(|v| v.as_str()) {
            if !rawdata.is_empty() {
                prmflow.protocol.rawdata = rawdata.to_string();
            }
        }
        if let Some(offset) = status.reconcfg.get("offset").and_then(|v| v.as_str()) {
            prmflow.protocol.offset = offset.to_string();
        }
    } else {
        error!("[reconinital] failed to load protocol configure");
        status.jobdone = 0;
        status.errorcode = 100;
        status.errormessage = "Failed to load protocol configure".to_string();
        return;
    }
    // Note: the "system" and "protocol" are case-sensitive, but the keys inside of them are not.

    //series UID
    status.series_uid = "0.0.0.0".to_string(); // TBC

    // pipeline initial
    if let Some(pipe) = status.reconcfg.get("pipe") { 
        if status.pipeline.pipelineinitial(pipe) {
            status.jobdone = 0;
            status.errorcode = 100;
            status.errormessage = "Failed to load pipeline configure".to_string();
            return;
        }
    } else {
        error!("[reconinital] failed to load pipeline configure");
        status.jobdone = 0;
        status.errorcode = 100;
        status.errormessage = "Failed to load pipeline configure".to_string();
        return;
    }
    // to 'combine' the pipeline configure with loopings
    // TBC

    // default priority
    status.pipeline.set_default_priority();

    // prmflow.pipe
    prmflow.pipe.mirror(&status.pipeline);

    // load the pipeline-nodes configure from the json Map
    if let Some(pipe) = status.reconcfg.get("pipe") {
        prmflow.pipe.load_from_json(pipe.as_object().unwrap());
    }

    let maxthreads = 2; // tmp, I will set it in prmflow.system.maxthreads later
    for index in 0..maxthreads {
        status.currentjob.push(Arc::new(Mutex::new(CurrentStatus::default())));
    }


    // test
    // println!("status.pipeline: {:#?}", status.pipeline);
    // println!("prmflow.pipe: {:#?}", prmflow.pipe);

    //println!("prmflow.pipe.Air: {:#?}", prmflow.pipe.nodes["Air"]);

    // let a:n32 = n32::NAN;
    // println!("a: {}, {}", a, a.0);


    // to wake up the pipeline
    status.pipeline.nodes[0].sleeping = false;

    // job done
    status.jobdone = 1;
}

impl System {
    fn load_from_json(&mut self, src: &Value) {
        let logprefix = Some("[reconinital] prmlow.system:");
        // collimatorexplain, filetagsrule and filematchrule are objects
        src.copy_object_field("collimatorexplain", &mut self.collimatorexplain, logprefix);
        src.copy_object_field("filetagsrule", &mut self.filetagsrule, logprefix);
        src.copy_object_field("filematchrule", &mut self.filematchrule, logprefix);
        // GPUdeviceindex, 
        src.copy_usize_field("GPUdeviceindex", &mut self.GPUdeviceindex, Some(1), logprefix);
        // dicomdictionary
        src.copy_string_field("dicomdictionary", &mut self.dicomdictionary, Some("".to_string()), logprefix);
        // to set dicom-dictionary? later
        // defaultrawpoolsize, defaultimagepoolsize
        src.copy_usize_field("defaultrawpoolsize", &mut self.defaultrawpoolsize, Some(1024), logprefix);
        src.copy_usize_field("defaultimagepoolsize", &mut self.defaultimagepoolsize, Some(128), logprefix);
        // maxviewnumber, restartview
        src.copy_n32_field("maxviewnumber", &mut self.maxviewnumber, Some(n32::INFINITY), logprefix);
        src.copy_n32_field("restartview", &mut self.restartview, Some(n32::new(2000)), logprefix);
        // maxFOV, focalposition
        src.copy_f32_field("maxFOV", &mut self.maxFOV, Some(500.01), logprefix);
        src.copy_vec3f32_field("focalposition", &mut self.focalposition, Some(vec![(0.0, 0.0, 0.0)]), logprefix);
        // angulationcode, angulationzero
        src.copy_usize_field("angulationcode", &mut self.angulationcode, Some(1440), logprefix);
        src.copy_f32_field("angulationzero", &mut self.angulationzero, Some(0.0), logprefix);
        // movercode, moverzero, moverlength
        src.copy_usize_field("movercode", &mut self.movercode, Some(32), logprefix);
        src.copy_f32_field("moverzero", &mut self.moverzero, Some(0.0), logprefix);
        src.copy_f32_field("moverlength", &mut self.moverlength, Some(1.0), logprefix);
        // slicezebra, ZebraOrder
        src.copy_bool_field("slicezebra", &mut self.slicezebra, Some(false), logprefix);
        src.copy_usize_field("ZebraOrder", &mut self.ZebraOrder, Some(1), logprefix);
        // concyclic
        src.copy_bool_field("concyclic", &mut self.concyclic, Some(false), logprefix);
        // detector_corr, corrpath, corrext
        src.copy_string_field("detector_corr", &mut self.detector_corr, Some("".to_string()), logprefix);
        src.copy_string_field("corrpath", &mut self.corrpath, Some("".to_string()), logprefix);
        src.copy_string_field("corrext", &mut self.corrext, Some(".corr".to_string()), logprefix);
        // inputbuffersize
        src.copy_usize_field("inputbuffersize", &mut self.inputbuffersize, Some(1024), logprefix);
    }
}

impl Protocol {
    fn load_from_json(&mut self, src: &Value, system: &System, status: &Status) {
        let logprefix = Some("[reconinital] prmlow.protocol:");
        let a = src.get("protocolname").unwrap_or(&Value::String("".to_string()));
        // protocolname
        src.copy_string_field("protocolname", &mut self.protocolname, Some("".to_string()), logprefix);
        // seriesindex
        src.copy_usize_field("seriesindex", &mut self.seriesindex, Some(status.series_index), logprefix);
        // rawdata, offset
        src.copy_string_field("rawdata", &mut self.rawdata, Some("".to_string()), logprefix);
        src.copy_string_field("offset", &mut self.offset, Some("".to_string()), logprefix);
        // default outputpath
        let mut outputpath_default = Path::new(&self.rawdata)
            .parent()
            .map(|p| p.to_string_lossy().into_owned())
            .unwrap_or_default();
        if outputpath_default.is_empty() {
            outputpath_default = ".".to_string();
        } else {
            outputpath_default = outputpath_default + "/dcm";
        }
        // outputpath
        src.copy_string_field("outputpath", &mut self.outputpath, Some(outputpath_default), logprefix);
        // scan: Static, Axial, Helical, Conveyor, or NULL
        let mut scan_str = "NULL".to_string();
        src.copy_string_field("scan", &mut scan_str, Some("NULL".to_string()), logprefix);
        self.scan_name(&scan_str);
        // collimator
        src.copy_string_field("collimator", &mut self.collimator, Some("".to_string()), logprefix);
        // pixelspacing
        let pixelspacing_default = 
            self.reconFOV / std::cmp::min(self.imagesize.0, self.imagesize.1) as f32;
        src.copy_f32tuple_field("pixelspacing", &mut self.pixelspacing, 
            Some((pixelspacing_default, pixelspacing_default)), logprefix);
        // windowcenter, windowwidth
        src.copy_f32_field("windowcenter", &mut self.windowcenter, Some(0.0), logprefix);
        src.copy_f32_field("windowwidth", &mut self.windowwidth, Some(0.0), logprefix);
        // reconcenter
        src.copy_f32tuple_field("reconcenter", &mut self.reconcenter, Some((0.0, 0.0)), logprefix);
        // reconkernel
        src.copy_string_field("reconkernel", &mut self.reconkernel, Some("".to_string()), logprefix);
        // startangle
        src.copy_f32_field("startangle", &mut self.startangle, Some(0.0), logprefix);
        // tubeangle
        src.copy_f32_field("tubeangle", &mut self.tubeangle, Some(self.startangle), logprefix);
        // matlab: regexp(protocol.collimator, '\<([\d \.]+)x', 'tokens'); "32x1.5" -> 32 slices
        let slicenumber_default = Regex::new(r"^(\d+)x")
            .unwrap()
            .captures(self.collimator.as_str())
            .and_then(|c| c.get(1))
            .and_then(|m| m.as_str().parse::<usize>().ok())
            .unwrap_or(0);
        if slicenumber_default == 0 {
            error!("[reconinital] failed to parse slicenumber from collimator '{}'", self.collimator);
        }
        // slicenumber
        src.copy_usize_field("slicenumber", &mut self.slicenumber, Some(slicenumber_default), logprefix);
        // matalb: regexp(protocol.collimator, 'x([\d \.]+)\>', 'tokens'); "32x1.5" -> 1.5 mm
        let collimatedslicethickness_default = Regex::new(r"x([\d.]+)\s*$")
            .unwrap()
            .captures(self.collimator.as_str())
            .and_then(|c| c.get(1))
            .and_then(|m| m.as_str().parse::<f32>().ok())
            .unwrap_or(0.0);
        // collimatedslicethickness
        src.copy_f32_field("collimatedslicethickness", &mut self.collimatedslicethickness, 
            Some(collimatedslicethickness_default), logprefix);
        // imagethickness
        src.copy_f32_field("imagethickness", &mut self.imagethickness, Some(self.collimatedslicethickness), logprefix);
        // imageincrement
        src.copy_f32_field("imageincrement", &mut self.imageincrement, Some(self.imagethickness), logprefix);
        // totalcollimationwidth
        let totalcollimationwidth_default = self.collimatedslicethickness * self.slicenumber as f32;
        src.copy_f32_field("totalcollimationwidth", &mut self.totalcollimationwidth, 
           Some(totalcollimationwidth_default), logprefix);
        // rotationspeed
        src.copy_f32_field("rotationspeed", &mut self.rotationspeed, Some(1.0), logprefix);
        // couchspeed
        src.copy_f32_field("couchspeed", &mut self.couchspeed, Some(0.0), logprefix);
        // default ouchdirection: sign of couchspeed and shotcouchstep (>0 -> 1, <0 -> -1, ==0 -> 0)
        let couchdirection_default = (self.couchspeed.signum() + self.shotcouchstep.signum()) as i32;
        // couchdirection: sign of couchspeed <or> sign of shotcouchstep
        src.copy_i32_field("couchdirection", &mut self.couchdirection, Some(couchdirection_default), logprefix);
        // default tablefeedperrotation
        let mut tablefeedperrotation_default = 0.0_f32;
        match self.scan.as_str() {
            "Helical" | "Conveyor" => {
                tablefeedperrotation_default = self.couchspeed * self.rotationspeed;
            }
            "Axial" => {
                tablefeedperrotation_default = self.shotcouchstep.abs();
            }
            _ => {}

        }
        // tablefeedperrotation
        src.copy_f32_field("tablefeedperrotation", &mut self.tablefeedperrotation, Some(tablefeedperrotation_default), logprefix);
        // imageorientationpatient
        let imageorientationpatient_default = 
            vec![1.0, 0.0, 0.0, 0.0, (self.gantrytilt * PI / 180.0).cos(), (self.gantrytilt * PI / 180.0).sin()];
        src.copy_vecf32_field("imageorientationpatient", &mut self.imageorientationpatient, Some(imageorientationpatient_default), logprefix);
        // default focalmode
        let focalmode_default = match self.focalspot {
            1 => "QFS".to_string(),
            6 => "XDFS".to_string(),
            24 => "ZDFS".to_string(),
            _ => "NULL".to_string(),
        }; // Note: we should not rely those default FocalMode settings, 
        // focalmode
        src.copy_string_field("focalmode", &mut self.focalmode, Some(focalmode_default), logprefix);
        // KV, mA, bowtie, focalsize: used by corr file matching
        src.copy_i32_field("KV", &mut self.KV, Some(0), logprefix);
        src.copy_i32_field("mA", &mut self.mA, Some(0), logprefix);
        src.copy_i32_field("bowtie", &mut self.bowtie, Some(0), logprefix);
        src.copy_i32_field("focalsize", &mut self.focalsize, Some(0), logprefix);
        // tocarrythepools
        // the default is true because the pipelinereplicate is always true.
        src.copy_bool_field("tocarrythepools", &mut self.tocarrythepools, Some(true), logprefix);
        // rawdatasize
        src.copy_usize_field("rawdatasize", &mut self.rawdatasize, Some(0), logprefix);
        // datablock, only used in debug
        src.copy_usize_field("datablock", &mut self.datablock, Some(512), logprefix);
        // viewnumber is views per shot; helical uses one shot
        src.copy_n32_field("startview", &mut self.startview, Some(n32::ZERO), logprefix);
        src.copy_n32_field("startshot", &mut self.startshot, Some(n32::ZERO), logprefix);
        src.copy_n32_field("viewnumber", &mut self.viewnumber, Some(n32::ZERO), logprefix);
        src.copy_n32_field("shotnumber", &mut self.shotnumber, Some(n32::ZERO), logprefix);
        src.copy_usize_field("viewperrot", &mut self.viewperrot, Some(0), logprefix);
        src.copy_string_field("rawdatastyle", &mut self.rawdatastyle, Some("24bit".to_string()), logprefix);
        // online
        src.copy_bool_field("online", &mut self.online, Some(false), logprefix);
    }
}

impl StatusPipeLine {
    fn pipelineinitial(&mut self, pipe: &Value) -> bool{
        // check if the pipeline configure is a object
        if pipe.as_object().is_none() {
            error!("[reconinital] Illegal pipeline configure");
            return true;
        }
        // check if the StatusPipeLine is empty
        if !self.nodes.is_empty() || !self.pipelinehash.is_empty() {
            error!("[reconinital] status.pipeline has not been reseted before pipelineinitial");
            return true;
        }
        // check the loadrawdata node (could be named readrawdata / readraw)
        let has_raw_reader = pipe.as_object().unwrap().keys().any(|key| {
            let name = key.split('_').next().unwrap_or(key).to_ascii_lowercase();
            name == "loadrawdata" || name == "readrawdata" || name == "readraw"
        });
        if !has_raw_reader {
            self.push("loadrawdata".to_string()); 
        }
        // loop the pipeline nodes configure
        for (key, value) in pipe.as_object().unwrap() {
            if key.is_empty() || key.starts_with("#") {
                continue;
            }
            // split the key by '_'
            // let key0 = key.split("_").collect::<Vec<&str>>();
            let key0 = key.split("_").nth(0).unwrap_or("").to_string();
            if key0 == "loop" {
                // a loop node
                if let (Some(gotonode), Some(times)) =
                        (value.as_object().unwrap().get("goto").and_then(|v| v.as_str()), 
                        value.as_object().unwrap().get("times").and_then(|v| v.as_u64())) {
                    let mut gotonode_index: Option<usize> = None;
                    // try to get the gotonode in pipelinehash
                    if let Some(index) = self.pipelinehash.get(gotonode) {
                        gotonode_index = Some(index.clone());
                    } else {
                        // try to find the first self.nodes[index].nodename == gotonode
                        for index in 0..self.len() {
                            if self.nodes[index].nodename_cfg == gotonode {
                                gotonode_index = Some(index.clone());
                                warn!("[reconinital] found gotonode '{}', but it was renamed in '{}' for looping. \
                                       Fix the pipeline configure to avoid this warning.", 
                                    gotonode, self.nodename_at_index(index));
                                break;
                            }
                        }
                        // That is to tolerence the nodes be looped in nodename_00 styles
                        // but, we suggest user should not do this.
                    }
                    // take the gotonode_index or return error
                    if gotonode_index.is_none() {
                        error!("[reconinital] Illegal pipeline configure: gotonode {} not found", gotonode);
                        return true;
                    }
                    let gotonode_index = gotonode_index.unwrap();
                    // get the nodenames from gotonode_index to the end of the pipeline
                    let len0 = self.len();
                    let nodenames: Vec<String> = self.nodes[gotonode_index..len0]
                        .iter()
                        .map(|node| node.nodename.clone())
                        .collect();
                    // println!("nodenames1: {}", self.nodes[gotonode_index].nodename);
                    // println!("nodenames: {:#?}", nodenames);
                    // for iloop 0 rename the nodes to nodename_00 
                    for nodename in &nodenames {
                        self.rename(nodename.clone(), format!("{}_{:02}", nodename, 0));
                    }
                    // for iloop in 1 to times-1 copy the nodes to nodename_01, nodename_02, ...
                    for iloop in 1..times {
                        for nodename in &nodenames {
                            self.push_rename(format!("{}_{:02}", nodename, iloop), nodename.clone());
                        }
                    }
                }
                continue;
            }

            match value {
                Value::Object(_) => {
                    // check if the node is a loop node: contain "loop" and whose value is a number (the times)
                    if let Some(times) = value.as_object().unwrap().get("loop")
                        .and_then(|v| v.as_u64()) {
                        for iloop in 0..times {
                            self.push_rename(format!("{}_{:02}", key, iloop), key.clone());
                            // let nodename_loop = format!("{}_{:02}", key, iloop);
                            // self.rename(key.clone(), nodename_loop);
                        }
                    }
                    else {
                        self.push(key.clone());
                    }
                }
                Value::String(_) => self.push(key.clone()),            
                _ => {
                    error!("[reconinital] Illegal pipeline configure");
                    return true;
                }
            }
        }
        // add a NULL node to the end of the pipeline
        self.push("NULL".to_string());
        // set the node name
        // self.set_nodename();
        // Ok
        return false;
    }

    fn set_default_priority(&mut self) {
        for index in 0..self.nodes.len() {
            self.nodes[index].priority = index as i32;
        }
    }
}
