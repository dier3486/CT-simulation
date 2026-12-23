pub mod threadpool;
pub mod nodestep;
// to use log4rs
use log::{error, info};
use serde_json::{Map, Value};

use crate::recon::n32;
use crate::IO::config::JsonMapExt;

// the PipeLineParam is the Matlab, defaultpipeprm()
/*
% call me in prepare,
% prmflow.pipe.(nodename).pipeline = defaultpipeprm();

% I know it was called in pipelineinitial.m
pipeline = struct();

pipeline.priostep = true;
pipeline.poststep = true;
pipeline.kernellevel = 0;       % 0, 1 (or 2 not yet)
pipeline.viewrely = [0 0];
pipeline.viewrely_out = [0 0];
pipeline.relystrategy = 'NULL';
pipeline.inputminlimit = 1;
pipeline.inputmaxlimit = inf;
pipeline.outputminlimit = 0;
pipeline.outputmaxlimit = inf;
pipeline.viewdelay = 0;
pipeline.viewexpand = 0;
pipeline.viewextra = [0 0];
pipeline.viewrescale = [1 1];
pipeline.viewcommon = nan;   
pipeline.viewcommonfactor = 1;
pipeline.outputmethod = 'NULL';
pipeline.iscarried = false;
pipeline.currcirculte = [];
pipeline.nextcirculte = [];
pipeline.objecttype = [];       % do not set this in recon configure file, user can only set inputobjecttype/nextobjecttype.
pipeline.inputobjecttype = 'NULL';
pipeline.nextobjecttype = 'NULL';
pipeline.currdatasize = nan; 
pipeline.nextdatasize = nan;
pipeline.currpoolsize = nan;     
pipeline.nextpoolsize = nan;
pipeline.keepbottom = [];       % not used, user can not set it in recon configure file
pipeline.nextkeepbottom = nan;  % do not set this in recon configure file, it is remained to the prepare function
pipeline.currgpuDevice = 0;     % uint, 0: CPU, 1: GPU#1, other: not now (will could be a vector)
pipeline.nextgpuDevice = 0;     % uint, 0: CPU, 1: GPU#1, other: not now (will could be a vector)
pipeline.currResource = 0;      % uint, 0: default, 1: Matlab, 2: sharedC (lib.pointer)
pipeline.nextResource = 0;      % uint, 0: default, 1: Matlab, 2: sharedC (lib.pointer)
pipeline.GPUonoff = -1;         % GPUonoff flag, -1: default, 0: close, 1: on.
pipeline.nextdatabasis = 0;     % real/complex flag, 0: default, 1: real, 2: complex, 3: 3-basis, 4: quaternion.
                                % we don't have 'currdatabasis' because user can not set it
pipeline.CUDAonoff = false;     % call cuda dll, very limited

% all those nan and inf are special int.
end */#[derive(Debug, Clone)]
pub struct PipeLineParam {
    pub priostep: bool,
    pub poststep: bool,
    pub kernellevel: i32,             // 0, 1 (2 not yet)
    pub viewrely: (i32, i32),
    pub viewrely_out: (i32, i32),
    pub relystrategy: u32,
    pub inputminlimit: n32,
    pub inputmaxlimit: n32,
    pub outputminlimit: n32,
    pub outputmaxlimit: n32,
    pub viewdelay: i32,
    pub viewdelayed: i32,
    pub viewexpand: i32,
    pub viewextra: (i32, i32),
    pub viewrescale: (i32, i32),
    pub viewcommon: n32,
    pub viewcommonfactor: n32,
    pub outputmethod: String,
    pub iscarried: bool,
    pub currcirculte: Option<bool>,       // MATLAB []
    pub nextcirculte: Option<bool>,       // MATLAB []
    pub objecttype: String,      // to be replaced by ObjectType
    pub inputobjecttype: String,
    pub nextobjecttype: String,
    pub currdatasize: n32,
    pub nextdatasize: n32,
    pub currpoolsize: n32,
    pub nextpoolsize: n32,
    pub currkeepbottom:  n32,         
    pub nextkeepbottom: n32,          // not set from the configure file
    pub currgpudevice: u32,           // 0: CPU, 1: GPU#1
    pub nextgpudevice: u32,
    pub currresource: u32,            // 0: default, 1: CPU, 2: sharedC
    pub nextresource: u32,
    pub currdatabasis: i32,           // 0 default, 1 real, 2 complex, 3 3-basis, 4 quaternion
    pub nextdatabasis: i32,           // 0 default, 1 real, 2 complex, 3 3-basis, 4 quaternion
    pub cudaonoff: bool,
    pub nodetype: String,
}

impl Default for PipeLineParam {
    fn default() -> Self {
        Self {
            priostep: true,
            poststep: true,
            kernellevel: 0,
            viewrely: (0, 0),
            viewrely_out: (0, 0),
            relystrategy: 0,
            inputminlimit: n32::new(1),
            inputmaxlimit: n32::INFINITY,
            outputminlimit: n32::ZERO,
            outputmaxlimit: n32::INFINITY,
            viewdelay: 0,
            viewdelayed: 0,
            viewexpand: 0,
            viewextra: (0, 0),
            viewrescale: (1, 1),
            viewcommon: n32::NAN,
            viewcommonfactor: n32::new(1),
            outputmethod: "NULL".to_string(),
            iscarried: false,
            currcirculte: None,
            nextcirculte: None,
            objecttype: "NULL".to_string(),
            inputobjecttype: "NULL".to_string(),
            nextobjecttype: "NULL".to_string(),
            currdatasize: n32::NAN,
            nextdatasize: n32::NAN,
            currpoolsize: n32::NAN,
            nextpoolsize: n32::NAN,
            currkeepbottom: n32::NAN,
            nextkeepbottom: n32::NAN,
            currgpudevice: 0,
            nextgpudevice: 0,
            currresource: 0,
            nextresource: 0,
            currdatabasis: 0,
            nextdatabasis: 0,
            cudaonoff: false,
            nodetype: "NULL".to_string(),
        }
    }
}

impl PipeLineParam {
    // load the pipeline from json Value
    pub fn load_from_json(&mut self, src: &Value, logprefix: Option<&str>) {
        // logprefix is optional, if None, use "[PrmPipeLine]:"
        let logprefix = Some(logprefix.unwrap_or("[PrmPipeLine]:"));
        src.copy_bool_field("priostep", &mut self.priostep, Some(true), logprefix);
        src.copy_bool_field("poststep", &mut self.poststep, Some(true), logprefix);
        src.copy_i32_field("kernellevel", &mut self.kernellevel, Some(0), logprefix);
        src.copy_i32tuple_field("viewrely", &mut self.viewrely, Some((0, 0)), logprefix);
        // the viewrely_out is unsetable in the configure file
        //src.copy_i32tuple_field("viewrely_out", &mut self.viewrely_out, Some((0, 0)), logprefix);
        src.copy_u32_field("relystrategy", &mut self.relystrategy, None, logprefix);
        src.copy_n32_field("inputminlimit", &mut self.inputminlimit, Some(n32::new(1)), logprefix);
        src.copy_n32_field("inputmaxlimit", &mut self.inputmaxlimit, Some(n32::INFINITY), logprefix);
        src.copy_n32_field("outputminlimit", &mut self.outputminlimit, Some(n32::ZERO), logprefix);
        src.copy_n32_field("outputmaxlimit", &mut self.outputmaxlimit, Some(n32::INFINITY), logprefix);
        src.copy_i32_field("viewdelay", &mut self.viewdelay, Some(0), logprefix);
        // // the viewdelayed is unsetable in the configure file
        src.copy_i32_field("viewexpand", &mut self.viewexpand, Some(0), logprefix);
        src.copy_i32tuple_field("viewextra", &mut self.viewextra, Some((0, 0)), logprefix);
        src.copy_i32tuple_field("viewrescale", &mut self.viewrescale, Some((1, 1)), logprefix);
        src.copy_n32_field("viewcommon", &mut self.viewcommon, Some(n32::NAN), logprefix);
        src.copy_n32_field("viewcommonfactor", &mut self.viewcommonfactor, Some(n32::new(1)), logprefix);
        src.copy_string_field("outputmethod", &mut self.outputmethod, None, logprefix);
        src.copy_bool_field("iscarried", &mut self.iscarried, Some(false), logprefix);
        src.copy_option_bool_field("currcirculte", &mut self.currcirculte, None, logprefix);
        src.copy_option_bool_field("nextcirculte", &mut self.nextcirculte, None, logprefix);
        src.copy_string_field("objecttype", &mut self.objecttype, Some("NULL".to_string()), logprefix);
        src.copy_string_field("inputobjecttype", &mut self.inputobjecttype, Some("NULL".to_string()), logprefix);
        src.copy_string_field("nextobjecttype", &mut self.nextobjecttype, Some("NULL".to_string()), logprefix);
        src.copy_n32_field("currdatasize", &mut self.currdatasize, Some(n32::NAN), logprefix);
        src.copy_n32_field("nextdatasize", &mut self.nextdatasize, Some(n32::NAN), logprefix);
        src.copy_n32_field("currpoolsize", &mut self.currpoolsize, Some(n32::NAN), logprefix);
        src.copy_n32_field("nextpoolsize", &mut self.nextpoolsize, Some(n32::NAN), logprefix);
        src.copy_n32_field("keepbottom", &mut self.currkeepbottom, Some(n32::NAN), logprefix);
        src.copy_n32_field("nextkeepbottom", &mut self.nextkeepbottom, Some(n32::NAN), logprefix);
        src.copy_u32_field("currgpudevice", &mut self.currgpudevice, Some(0), logprefix);
        src.copy_u32_field("nextgpudevice", &mut self.nextgpudevice, Some(0), logprefix);
        src.copy_u32_field("currresource", &mut self.currresource, Some(0), logprefix);
        src.copy_u32_field("nextresource", &mut self.nextresource, Some(0), logprefix);
        src.copy_i32_field("currdatabasis", &mut self.currdatabasis, Some(0), logprefix);
        src.copy_i32_field("nextdatabasis", &mut self.nextdatabasis, Some(0), logprefix);
        src.copy_bool_field("cudaonoff", &mut self.cudaonoff, Some(false), logprefix);
    }
}