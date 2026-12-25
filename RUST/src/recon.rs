use serde_json::{Value, Map};
use std::collections::HashMap;
use std::sync::atomic::{AtomicU16, Ordering};
use std::sync::{Arc, Mutex, mpsc::{self, Sender, Receiver}};

pub mod reconprocess;
pub mod recon_access;
pub mod pipelinelib;
pub mod nodes;
// to use log4rs
use log::{error, info, trace};

use crate::IO::config;

// status
#[derive(Debug, Clone, Default)]
pub struct Status {
    reconcfg: Map<String, Value>,
    path: Map<String, Value>,
    task_uid: String,           // dicom: StudyInstanceUID
    series_index: usize,
    series_uid: String,         // dicom: SeriesInstanceUID
    pipeline: StatusPipeLine,
    seriesdone: bool,
    torestart: bool,
    nodename: String,
    currentjob: Vec<Arc<Mutex<CurrentStatus>>>,
    errorcode: i32,
    errormessage: String,
    jobdone: usize,
}

impl Status{
    pub fn new(rootid: &String) -> Status {
        let mut status = Status::default();
        // we shall include a dicom uid function, later
        status.task_uid = rootid.clone();

        status
    }

    // series initial, copy the reconcfg.recon[iseries] to status.reconcfg
    pub fn seriesinitial(&mut self, reconcfg: &Value, iseries: usize) -> bool{
        if let Some(path) = reconcfg["path"].as_object() {
            self.path = path.clone();
        }
        if let Some(recon) = reconcfg["recon"].as_array() {
            // let a = recon[*iseries].as_object().unwrap();
            if iseries < recon.len() {
                let reconcfg = &mut recon[iseries].as_object().unwrap().clone();
                // subconfigure (nested readcfgfile errors bubble to the caller)
                if let Err(err) = config::subconfigure(reconcfg, &self.path) {
                    error!("{}", err);
                    return true;
                }
                // config::subconfigure(reconcfg);
                self.series_index = iseries;
                self.reconcfg = reconcfg.to_owned();
                // status fields initialization
                self.jobdone = 0;
                self.errorcode = 0;
                self.errormessage = "".to_string();
                self.seriesdone = false;
                self.torestart = false;
                self.nodename = "".to_string();
                //self.currentjob = CurrentStatus::default();
                self.pipeline = StatusPipeLine::new();
                return false
            } else {
                true
            }
        } else {
            true
        }
    }
}

#[derive(Debug, Clone)]
pub struct CurrentStatus {
    pub nodename: String,
    pub topass: bool,
    pub torunpoststep: bool,
    pub nextnode: String,
    pub carrynode: String,
    pub pipeline: CurrentJobPipeline,
    pub jobdone: usize,
    pub errorcode: i32,
    pub errormessage: String,
    pub jobrunning: bool,
}

#[derive(Debug, Clone)]
pub(crate) struct CurrentJobPipeline {
    pub readnumber: i32,
    pub writenumber: i32,
    pub newAvail: i32,
    pub Nexpand: i32,
    pub isshotstart: bool,
    pub isshotend: bool,
    pub Index_in: (i32, i32),
    pub Index_out: (i32, i32),
    pub Index_avail: (i32, i32),
    pub Ninres: i32,
    pub minlimit: i32,
    pub Do2i: i32,
}

impl CurrentStatus {
    pub fn Err(&mut self, errorcode: i32, errormessage: impl Into<String>) {
        self.jobdone = 0;
        self.errorcode = errorcode;
        self.errormessage = errormessage.into();
    }
}

impl Default for CurrentStatus {
    fn default() -> Self {
        Self {
            topass: false,
            nodename: "".to_string(),
            torunpoststep: true,
            nextnode: "".to_string(),
            carrynode: "NULL".to_string(),
            pipeline: CurrentJobPipeline::default(),
            jobdone: 0,
            errorcode: 0,
            errormessage: String::new(),
            jobrunning: false,
        }
    }
}

impl Default for CurrentJobPipeline {
    fn default() -> Self {
        Self {
            readnumber: 0,
            writenumber: 0,
            newAvail: 0,
            Nexpand: 0,
            isshotstart: false,
            isshotend: false,
            Index_in: (0, 0),
            Index_out: (0, 0),
            Index_avail: (0, 0),
            Ninres: 0,
            minlimit: 1,
            Do2i: 0,
            // jobdone: 0,
            // errorcode: 0,
            // errormsg: String::new(),
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct Prmflow {
    path: Map<String, Value>,
    system: System,
    protocol: Protocol,
    pipe: PrmPipeLine,
    iostandard: String,
    corrpath: String,
    corrtable: Map<String, Value>,
    raw: PrmRaw,
}

// prmflow
impl Prmflow {
    fn new() -> Self {
        Self {
            path: Map::new(),
            system: System::default(),
            protocol: Protocol::default(),
            pipe: PrmPipeLine::new(),
            iostandard: String::new(),
            corrpath: String::new(),
            corrtable: Map::new(),
            raw: PrmRaw::default(),
        }
    }
}

#[derive(Debug, Clone, Default)]
struct PrmPipeLine {
    nodes: HashMap<String, nodes::NodeParam>,
}
    
impl PrmPipeLine {
    fn new() -> Self {
        Self {
            nodes: HashMap::new(),
        }
    }
    // copy the pipeline from statuspipeline to prmpipeline
    fn mirror(&mut self, statuspipeline: &StatusPipeLine) {
        self.nodes = statuspipeline.pipelinehash.iter()
            .map(|(nodename, index)| (nodename.clone(), statuspipeline.nodes[*index].defaultparam()))
            .collect();
        // Note: the status.pipeline.pipelinehash(nodename, _) is the 'finally' nodename in pipeline. 
        // And, the status.pipeline.nodes[index].nodename is the configure nodename which defined in the recon configure file.
        // They are not always the same due to the loop feature.
    }
    // load the nodes' configure from the json file
    fn load_from_json(&mut self, src: &Map<String, Value>) {
        for (node, param) in self.nodes.iter_mut() {
            if let Some(cfg) = src.get(node) {
                param.load_from_json(cfg);
            }
        }
    }
}

#[derive(Debug, Clone, Default)]
struct System {
    collimatorexplain: Map<String, Value>,
    filetagsrule: Map<String, Value>,
    filematchrule: Map<String, Value>,
    GPUdeviceindex: usize,
    dicomdictionary: String,
    defaultrawpoolsize: usize,
    defaultimagepoolsize: usize,
    maxviewnumber: n32,
    restartview: n32,
    maxFOV: f32,
    focalposition: Vec<(f32, f32, f32)>,
    angulationcode: usize,
    angulationzero: f32,
    movercode: usize,
    moverzero: f32,
    moverlength: f32,
    slicezebra: bool,
    ZebraOrder: usize,
    concyclic: bool,
    detector_corr: String,
    corrpath: String,
    corrext: String,
    detector: Value,
    inputbuffersize: usize,
}

#[derive(Debug, Clone, Default)]
struct Protocol {
    protocolname: String,           // dicom: ProtocolName
    seriesindex: usize,         
    rawdata: String,
    offset: String,
    outputpath: String,
    collimator: String,
    scan: String,                   // Static, Axial, Helical, Conveyor, NULL
    imagesize: (usize, usize),
    pixelspacing: (f32, f32),     // dicom: PixelSpacing
    imagethickness: f32,          // dicom: ImageThickness
    imageincrement: f32,          // dicom: ImageIncrement
    shotcouchstep: f32,
    couchspeed: f32,              
    couchdirection: i32,
    gantrytilt: f32,
    focalspot: u64,
    focalsize: i32,
    KV: i32,
    mA: i32,
    bowtie: i32,
    reconcenter: (f32, f32),
    windowcenter: f32,
    windowwidth: f32,
    reconkernel: String,
    reconFOV: f32,                 // dicom: ReconFOV
    startangle: f32,
    tubeangle: f32,                 // dicom: TubeAngle
    collimatedslicethickness: f32,  // dicom: CollimatedSliceThickness
    slicenumber: usize,             // dicom: SliceNumber(?)
    totalcollimationwidth: f32,     // dicom: TotalCollimationWidth
    rotationspeed: f32,             // the rotation speed is sec per rotation, there for it is 1/(rad/s) but not a speed really
    tablefeedperrotation: f32,      // dicom: TableFeedPerRotation
    imageorientationpatient: Vec<f32>,  // dicom: ImageOrientationPatient
    focalmode: String,     
    tocarrythepools: bool,
    rawdatasize: usize,
    datablock: usize,
    startshot: n32,
    shotnumber: n32,
    startview: n32,
    viewnumber: n32,
    viewperrot: usize,
    rawdatastyle: String,
    
    online: bool,
}

#[derive(Debug, Clone, Default)]
struct PrmRaw {
    startview: n32,
    viewnumber: n32,
    Nview: n32,
    restartview: n32,
    online: bool,
    // Nblock: usize,
    // iblock: usize,
    // datablocksize: Vec<usize>,
    // viewread: usize,
    // filereadpoint: n32,
    rawdatastyle: String,
    rawdatasize: usize,
    Npixel: usize,
    Nslice: usize,
    // formatversion: String,
}

impl Protocol {
    fn scan_name(&mut self, s: &str) {
        self.scan = match s.trim().to_lowercase().as_str() {
            "static" => "Static".to_string(),
            "axial" => "Axial".to_string(),
            "helical" => "Helical".to_string(),
            "conveyor" => "Conveyor".to_string(),
            _ => "NULL".to_string(),
        };
    }
}

// Dataflow
#[derive(Debug, Clone, Default)]
struct Dataflow{
    pipepool: HashMap<(String, String), Vec<Arc<Mutex<PipePool>>>>,
    // node-private buffers, registered by nodes that use them
    bufferresource: HashMap<String, Arc<Mutex<nodes::NodeBuffer>>>,
}

impl Dataflow {
    // get the next pool guard
    fn nextpool_guard(&self, nodename: &String, pipeline: &StatusPipeLine, idx: usize) -> Option<std::sync::MutexGuard<'_, PipePool>> {
        if nodename == "NULL" {
            return None;
        }
        let nextnodename = pipeline.get_next_nodename(nodename);
        if nextnodename != "NULL" {
            self.pipepool.get(&(nodename.clone(), nextnodename.clone()))?.get(idx)?.lock().ok()
        } else {
            None
        }
    }
    // get the previous pool guard
    fn prevpool_guard(&self, nodename: &String, pipeline: &StatusPipeLine, idx: usize) -> Option<std::sync::MutexGuard<'_, PipePool>> {
        if nodename == "NULL" {
            return None;
        }
        let prevnodename = pipeline.get_prev_nodename(nodename);
        if prevnodename != "NULL" {
            self.pipepool.get(&(prevnodename.clone(), nodename.clone()))?[idx].lock().ok()
        } else {    
            self.pipepool.get(&(nodename.clone(), nodename.clone()))?[idx].lock().ok()
        }
    }
    // to find out the final carry pool
    fn carryrecurse(&self, carrypool: CarryPool) -> CarryPool {
        // let currpools = self.pipepool(carrypool.0, carrypool.1)[carrypool.2];
        let currpool = self.pipepool.get(&(carrypool.0.clone(), carrypool.1.clone())).unwrap()[carrypool.2].lock().unwrap();
        if currpool.iscarried {
            self.carryrecurse(currpool.carrypool.clone())
        } else {
            carrypool
        }
    }
    fn print_pool_points_of(&self, writenode: &str, readnode: &str) {
        let Some(arc) = self.pipepool.get(&(writenode.to_string(), readnode.to_string())) else {
            println!("pool({}, {}) not found", writenode, readnode);
            return;
        };
        let pool = arc.first().unwrap().lock().unwrap();
        println!(
            "pool({}, {}) ReadPoint={} WritePoint={} AvailPoint={} ReadStart={} ReadEnd={} WriteStart={} WriteEnd={} poolsize={} WriteStuck={} isshotstart={} circulatemode={}",
            writenode,
            readnode,
            pool.ReadPoint,
            pool.WritePoint,
            pool.AvailPoint,
            pool.ReadStart,
            pool.ReadEnd,
            pool.WriteStart,
            pool.WriteEnd,
            pool.poolsize,
            pool.WriteStuck,
            pool.isshotstart,
            pool.circulatemode
        );
    }
}

// see matlab pipelineinital.m::defaultpool
#[derive(Debug, Clone, Default)]
struct PipePool {
    poolsize: n32,
    WritePoint: n32,
    WriteStart: n32,
    WriteEnd: n32,
    ReadPoint: n32,
    ReadStart: n32,
    ReadEnd: n32,
    AvailPoint: n32,
    recylestrategy: u8,         // 0: never recycle, 1: recycle, 2: when over a stage
    warningstage: n32,
    keepbottom: n32,
    prevWritePoint: n32,
    circulatemode: bool,
    isshotstart: bool,
    ReadViewindex: n32,
    AvailViewindex: n32,
    WriteStuck: bool,
    ReadStuck: bool,
    recycled: bool,
    //datafields: Vec<String>, // need not
    databasis: usize,           // the data basis of the data, 1: real, 2: complex, and 3 or more for multi-channel data.
    datasize: usize,           // the data size of the data (of each slice/view, e.g. 960x64 for rawdata, 512x512 for image data, etc.)
    data: PoolData,
    iscarried: bool,
    carrynode_matlab: String,        // the node name (currentnodename) of the carry pool (TODO: shall be a method
    carryindex_matlab: usize,        // the index of the carry pool (TODO: shall be a method)
    // Note: the carrynode, carryindex are values in matlab code, but here we should use the carrypool to look up 
    // the carrypools. 
    carrypool: CarryPool,      // the carry pool index: (currentnodename, previousnodename, index)
    carriages: Vec<CarryPool>, // the carriages of the carry pool
    bufferresource: String,    // the buffer resource of the carry pool, e.g. CPU, GPU, which device to use, etc.
    
    trace: Vec<PipePool>, // the trace of the carry pool
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct CarryPool(String, String, usize);

impl PipePool {
    fn new() -> Self {
        Self {
            poolsize: n32::INFINITY,
            WritePoint: n32::ZERO,     // NOTE: in matlab most of the 0 are 1, because the index starts from 1.
            WriteStart: n32::ZERO,
            WriteEnd: n32::INFINITY,
            ReadPoint: n32::ZERO,
            ReadStart: n32::ZERO,
            ReadEnd: n32::INFINITY,
            AvailPoint: n32::new(-1),   // 0-based last available index; -1 means the pool is empty
            recylestrategy: 1,
            warningstage: n32::INFINITY,
            keepbottom: n32::ZERO,
            prevWritePoint: n32::ZERO,
            circulatemode: false,
            isshotstart: true,
            ReadViewindex: n32::ZERO,
            AvailViewindex: n32::ZERO,  // NOTE: in matlab it is 0 and here is also 0
            WriteStuck: false,
            ReadStuck: false,
            recycled: true,
            // datafields: Vec::new(), // need not
            databasis: 1,
            datasize: 0,
            data: PoolData::None,
            iscarried: false,
            carrynode_matlab: "".to_string(),
            carryindex_matlab: 0,
            carrypool: CarryPool::default(),
            carriages: Vec::new(),
            bufferresource: "CPU".to_string(),
            trace: Vec::new(),
        }
    }

    // see matlab pipelineinitial.m::poolinitial
    fn initial(&mut self) {
        let Some(size) = self.poolsize.get() else {
            return;
        };
        if size <= 0 {
            return;
        }
        let n = size as usize;

        // first-node input (recylestrategy=0) keeps WriteEnd/ReadEnd at Inf
        if self.circulatemode && self.recylestrategy != 0 {
            self.WriteEnd = self.poolsize;
            self.ReadEnd = self.poolsize;
        }
        if self.warningstage.is_pos_infinity() {
            self.warningstage = self.poolsize;
        }

        // carried pools share the owner's data
        if self.iscarried {
            return;
        }
        match self.bufferresource.get(..3) {
            Some("CPU") => {
                match &mut self.data {
                    PoolData::Raw(raw) => {
                        raw.rawhead = vec![RawHead::default(); n];
                        raw.rawdata = vec![0.0; n.saturating_mul(self.datasize).saturating_mul(self.databasis.max(1))];
                    }
                    PoolData::Image(img) => {
                        img.imagehead = vec![ImageHead::default(); n];
                        img.image = vec![0.0; n.saturating_mul(self.datasize).saturating_mul(self.databasis.max(1))];
                    }
                    PoolData::InputBuffer(buf) => {
                        let viewbytes = if self.datasize == 0 { 1 } else { self.datasize };
                        buf.data = vec![0; n.saturating_mul(viewbytes)];
                    }
                    PoolData::None => {}
                }
            }
            Some("GPU") => {
                self.data = PoolData::None;
                // TODO: to be implemented
            }
            _ => {}
        }
        
    }
}

#[derive(Debug, Clone, Default)]
enum PoolData {
    Raw(Box<RawData>),
    // #[default]
    Image(Box<ImageData>),
    InputBuffer(Box<InputBuffer>),
    // Calibration(CalibrationData),
    #[default]
    None,
}

impl PoolData {
    fn newraw() -> Self {
        PoolData::Raw(Box::new(RawData::default()))
    }
    fn newimage() -> Self {
        PoolData::Image(Box::new(ImageData::default()))
    }
    fn newinputbuffer() -> Self {
        PoolData::InputBuffer(Box::new(InputBuffer::default()))
    }
}

#[derive(Debug, Clone, Default)]
struct InputBuffer {
    data: Vec<u8>,
}

#[derive(Debug, Clone, Default)]
struct RawData {
    rawhead: Vec<RawHead>,
    rawdata: Vec<f32>, // shall use Vec::with_capacity(n)
}

#[derive(Debug, Clone, Default)]
// the RawHead shall be extern "C" struct
struct RawHead{
    ReadingNumber: i64,
    ShotNumber: i64,
    IntegrationTime: i64,
    AngleEncoder: i64,
    TableEncoder: i64,
    TableGear: i64,
    mA: f32,
    KV: f32,
}

#[derive(Debug, Clone, Default)]
struct ImageData {
    imagehead: Vec<ImageHead>,
    image: Vec<f32>, // shall use Vec::with_capacity(n)
}

#[derive(Debug, Clone, Default)]
// the ImageHead shall be extern "C" struct
struct ImageHead{
    InstanceNumber: i64,
    // TODO: to be implemented
}

#[derive(Debug, Clone, Default)]
struct StatusPipeLine {
    pipelinehash: HashMap<String, usize>,
    nodes: Vec<StatusNode>,
}

impl StatusPipeLine {
    fn new() -> Self {
        Self {
            pipelinehash: HashMap::new(),
            nodes: Vec::new(),
        }
    }
    // length
    fn len(&self) -> usize {
        self.nodes.len()
    }
    // pipeline name at index: the key in pipelinehash, not nodename_cfg
    fn nodename_at_index(&self, index: usize) -> String {
        self.pipelinehash.iter()
            .find(|(_, i)| **i == index)
            .map(|(name, _)| name.clone())
            .unwrap_or_else(|| "NULL".to_string())
    }
    // find out the last node
    fn last_node(&self) -> String {
        self.pipelinehash.iter()
            .find(|(_, i)| self.nodes[**i].nextnode == "NULL")
            .map(|(name, _)| name.clone())
            .unwrap_or_else(|| "NULL".to_string())
    }
    // push a node to the pipeline (singlet line)
    fn push(&mut self, nodename: String) {
        if nodename == "NULL" {
            // add a NULL node to the end of the pipeline
            let nodeslen = self.nodes.len();
            if self.nodes.len() > 0 {
                self.nodes[nodeslen - 1].nextnode = "NULL".to_string();
            }
            return;
        }
        self.pipelinehash.insert(nodename.clone(), self.nodes.len());
        self.nodes.push(StatusNode::new(nodename.clone()));
        // new nodes length (be pushed)
        let nodeslen = self.nodes.len();
        if self.nodes.len() > 1 {
            self.nodes[nodeslen - 2].nextnode = nodename.clone();
            let prevname = self.nodename_at_index(nodeslen - 2);
            self.nodes[nodeslen - 1].prevnode = prevname;
        } else {
            self.nodes[nodeslen - 1].prevnode = "NULL".to_string();
        }
    }
    // push a node to the pipeline in another nodename
    fn push_rename(&mut self, nodename: String, nodename_cfg: String) {
        if nodename == "NULL" {
            // add a NULL node to the end of the pipeline
            let nodeslen = self.nodes.len();
            if self.nodes.len() > 0 {
                self.nodes[nodeslen - 1].nextnode = "NULL".to_string();
            }
            return;
        }
        self.pipelinehash.insert(nodename.clone(), self.nodes.len());
        self.nodes.push(StatusNode::new(nodename_cfg));
        let node_index = self.nodes.len() - 1;
        self.nodes[node_index].nodename = nodename.clone();
        if node_index > 0 {
            self.nodes[node_index - 1].nextnode = nodename.clone();
            let prevname = self.nodename_at_index(node_index - 1);
            self.nodes[node_index].prevnode = prevname;
            // println!("<push_rename> nodename: {}, self.nodes[{}].prevnode: {:#?}", nodename, node_index, self.nodes[node_index].prevnode);
        } else {
            self.nodes[node_index].prevnode = "NULL".to_string();
        }
    }
    // // push a node to the pipeline (complex line, TBC)
    // fn push_complex(&mut self, nodename: String, nodename_cfg: String) {
    //     let lastnode = self.last_node();
    //     if nodename == "NULL" {
    //         // add a NULL node to the end of the pipeline
    //         let nodeslen = self.nodes.len();
    //         if self.nodes.len() > 0 {
    //             self.nodes[nodeslen - 1].nextnode = "NULL".to_string();
    //         }
    //         return;
    //     }
    // }
    // // insert a node to the pipeline (it is not correct, TODO: to be fixed)
    // fn insert(&mut self, nodename: String, index: usize) {
    //     if index > self.nodes.len() {
    //         error!("[StatusPipeLine::insert] index is out of range");
    //         return;
    //     }
    //     self.pipelinehash.insert(nodename.clone(), index);
    //     self.nodes.insert(index, StatusNode::new(nodename.clone()));
    //     if index > 0 {
    //         self.nodes[index - 1].nextnode = nodename.clone();
    //         self.nodes[index].prevnode = self.nodes[index - 1].nodename_cfg.clone();
    //     } else {
    //         self.nodes[index].prevnode = "NULL".to_string();
    //     }
    //     if index < self.nodes.len() - 1 {
    //         self.nodes[index + 1].prevnode = nodename.clone();
    //         self.nodes[index].nextnode = self.nodes[index + 1].nodename_cfg.clone();
    //     } else {
    //         self.nodes[index].nextnode = "NULL".to_string();
    //     }
    // }
    // // remove a node in pipeline (it is not correct, TODO: to be fixed)
    // fn remove(&mut self, nodename: String) {
    //     if let Some(index) = self.pipelinehash.get(&nodename).map(|index| *index) {
    //         if index > 0 {
    //             self.nodes[index - 1].nextnode = self.nodes[index].nextnode.clone();
    //         }
    //         if index < self.nodes.len() - 1 {
    //             self.nodes[index + 1].prevnode = self.nodes[index].prevnode.clone();
    //         }
    //         self.pipelinehash.remove(&nodename);
    //         // Note: the self.nodes[index] is not removed, but the pipelinehash is removed.
    //     }
    // }
    // TODO: to be implemented for complex line (TBC)

    // rename
    fn rename(&mut self, oldname: String, newname: String) {
        if let Some(index) = self.pipelinehash.get(&oldname).map(|index| *index) {
            self.pipelinehash.remove(&oldname);
            self.pipelinehash.insert(newname.clone(), index);
            self.nodes[index].nodename = newname.clone();
            //self.nodes[index].nodename_cfg = oldname.clone();
            if index > 0 {
                self.nodes[index - 1].nextnode = newname.clone();
            }
            if index < self.nodes.len() - 1 {
                self.nodes[index + 1].prevnode = newname.clone();
            }
            // println!("<rename> nodename: {}, newname: {}, self.nodes[{}].prevnode: {:#?}", 
            //     oldname, newname, index, self.nodes[index].prevnode);
        }
    }
    // set node name (copy the pipelinehash to statusnode.nodename)
    fn set_nodename(&mut self) {
        for (nodename, index) in self.pipelinehash.iter() {
            self.nodes[*index].nodename = nodename.clone();
        }
    }
    // get a node
    fn get_node(&self, nodename: &String) -> Option<&StatusNode> {
        self.pipelinehash.get(nodename).map(|index| &self.nodes[*index])
    }
    // get prev nodename
    fn get_prev_nodename(&self, nodename: &String) -> String {
        self.get_node(nodename)
            .map(|node| node.prevnode.clone())
            .unwrap_or_else(|| "NULL".to_string())
    }
    //get next nodename
    fn get_next_nodename(&self, nodename: &String) -> String {
        self.get_node(nodename)
            .map(|node| node.nextnode.clone())
            .unwrap_or_else(|| "NULL".to_string())
    }

}

#[derive(Debug, Clone, Default)]
struct StatusNode {
    nodename: String,
    nodename_cfg: String,
    reconnode: String,
    nextnode: String,
    prevnode: String,
    priority: i32,
    sleeping: bool,
    pipeline_onoff: bool,
    prepared: bool,
    running: bool,
    recyclewaiting: bool,
    destroyed: bool,
    jobdone: usize,
    walltime: f32,
    branchnextnodes: Vec<String>,
    branchnextpoolindex: Vec<usize>,
}

impl StatusNode {
    pub fn new(nodename: String) -> Self {
        let mut node = StatusNode::default();
        node.nodename = nodename.clone();
        node.nodename_cfg = nodename.clone();
        node.reconnode = StatusNode::reconname(nodename);
        node.nextnode = "NULL".to_string();
        node.prevnode = "NULL".to_string();
        node.sleeping = true;
        node.pipeline_onoff = true;
        node
    }

    fn reconname(name: String) -> String {
        // split the name by _ and take the first part
        let parts = name.split('_').collect::<Vec<&str>>();
        parts[0].to_lowercase()
    }
}

#[derive(Clone, Default, Copy)]
// exetra i32 to support nan, infinity, neg_infinity
pub struct n32(i32);
impl n32 {
    // n32 nan, infinity, neg_infinity and zero
    pub(crate) const NAN: n32 = n32(i32::MIN);
    pub(crate) const INFINITY: n32 = n32(i32::MAX);
    pub(crate) const NEG_INFINITY: n32 = n32(i32::MIN + 1);
    pub(crate) const ZERO: n32 = n32(0);

    // new n32 from i32
    pub fn new(i: i32) -> n32 {
        n32(i)
    }
    // get i32 from n32
    pub fn get(self) -> Option<i32> {
        if self.is_finite() {
            Some(self.0)
        } else {
            None
        }
    }
    pub fn to_usize(self, default: usize) -> usize {
        self.get().map(|n| n.max(0) as usize).unwrap_or(default)
    }
    pub fn is_nan(self) -> bool {
        self.0 == Self::NAN.0
    }
    pub fn is_infinity(self) -> bool {
        self.0 == Self::INFINITY.0 || self.0 == Self::NEG_INFINITY.0
    }
    pub fn is_pos_infinity(self) -> bool {
        self.0 == Self::INFINITY.0
    }
    pub fn is_neg_infinity(self) -> bool {
        self.0 == Self::NEG_INFINITY.0
    }
    pub fn is_finite(self) -> bool {
        self.0 != Self::NAN.0 && self.0 != Self::INFINITY.0 && self.0 != Self::NEG_INFINITY.0
    }
    pub fn is_zero(self) -> bool {
        self.0 == Self::ZERO.0
    }
    pub fn sign(self) -> Self {
        if self.is_nan() {
            return Self::NAN;
        }
        if self.0 > 0 {
            return Self(1);
        }
        if self.0 < 0 {
            return Self(-1);
        }
        Self::ZERO
    }
    pub fn abs(self) -> Self {
        if self.is_nan() {
            return n32::NAN;
        }
        n32(self.0.abs())
    }
    // matlab mod
    pub fn modulo(self, other: Self) -> Self{
        if self.is_nan() || other.is_nan() {
            return n32::NAN;
        }
        if self.is_infinity() || other.is_infinity() {
            return n32::NAN;
        }
        if other.is_zero() {
            return n32::ZERO;
        }
        n32(self.0 % other.0)
    }
    // to f32
    pub fn to_f32(self) -> f32 {
        if self.is_nan() {
            return f32::NAN;
        }
        if self.is_pos_infinity() {
            return f32::INFINITY;
        }
        if self.is_neg_infinity() {
            return f32::NEG_INFINITY;
        }
        self.0 as f32
    }
}
impl std::cmp::PartialEq for n32 {
    fn eq(&self, other: &n32) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        self.0 == other.0
    }
    fn ne(&self, other: &n32) -> bool {
        !self.eq(other)
    }
}
impl std::cmp::PartialOrd for n32 {
    fn partial_cmp(&self, other: &n32) -> Option<core::cmp::Ordering> {
        if self.is_nan() || other.is_nan() {
            return None;
        }
        self.0.partial_cmp(&other.0)
    }
    // Optional overrides; the defaults already use partial_cmp.
    // NaN: partial_cmp is None, so all of these return false.
    fn lt(&self, other: &Self) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        self.0 < other.0
    }
    fn le(&self, other: &Self) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        self.0 <= other.0
    }
    fn gt(&self, other: &Self) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        self.0 > other.0
    }
    fn ge(&self, other: &Self) -> bool {
        if self.is_nan() || other.is_nan() {
            return false;
        }
        self.0 >= other.0
    }
}
impl std::ops::Neg for n32 {
    type Output = n32;
    fn neg(self) -> n32 {
        if self.is_nan() {
            return n32::NAN;
        }
        if self.is_pos_infinity() {
            return n32::NEG_INFINITY;
        }
        if self.is_neg_infinity() {
            return n32::INFINITY;
        }
        n32(-self.0)
    }
}
impl std::ops::Add for n32 {
    type Output = n32;
    fn add(self, other: n32) -> n32 {
        //n32(self.0 + other.0)
        if self.is_nan() || other.is_nan() {
            return n32::NAN;
        }
        if self.is_pos_infinity() && !other.is_neg_infinity() {
            return n32::INFINITY;
        }
        if !self.is_neg_infinity() && other.is_pos_infinity() {
            return n32::INFINITY;
        }
        if self.is_neg_infinity() && !other.is_pos_infinity() {
            return n32::NEG_INFINITY;
        }
        if !self.is_pos_infinity() && other.is_neg_infinity() {
            return n32::NEG_INFINITY;
        }
        if self.is_pos_infinity() && other.is_neg_infinity() {
            return n32::NAN;
        }
        if self.is_neg_infinity() && other.is_pos_infinity() {
            return n32::NAN;
        }
        if let Some(r) = self.0.checked_add(other.0) {
            let r = n32(r);
            if r.is_nan() {
                return n32::NEG_INFINITY;
            } else {
                return r;
            }
        } else {
            if other > Self::ZERO {
                return Self::INFINITY;
            } else {
                return Self::NEG_INFINITY;
            }
        }
    }
}
impl std::ops::Sub for n32 {
    type Output = n32;
    fn sub(self, other: n32) -> n32 {
        self + (-other)
    }
}
impl std::ops::Mul for n32 {
    type Output = n32;
    fn mul(self, other: n32) -> n32 {
        if self.is_nan() || other.is_nan() {
            return n32::NAN;
        }
        if self.is_infinity() || other.is_infinity() {
            match self.sign() * other.sign() {
                n32(1) => return n32::INFINITY,
                n32(-1) => return n32::NEG_INFINITY,
                _ => return n32::NAN,
            }
        }
        if let Some(r) = self.0.checked_mul(other.0) {
            let r = n32(r);
            if r.is_nan() {
                return n32::NEG_INFINITY;
            } else {
                return r;
            }
        } else {
            match self.sign() * other.sign() {
                n32(1) => return n32::INFINITY,
                n32(-1) => return n32::NEG_INFINITY,
                _ => return n32::NAN,
            }
        }
    }
}
impl std::ops::Div for n32 {
    type Output = n32;
    fn div(self, other: n32) -> n32 {
        if self.is_nan() || other.is_nan() {
            return n32::NAN;
        }
        if self.is_infinity() {
            if other.is_infinity() {
                return n32::NAN;
            }
            if other < Self::ZERO {
                return -self.clone();
            }
            return self.clone();
        }
        if other.is_infinity() {
            return Self::ZERO;
        }
        if other.is_zero() {
            match self.sign() {
                n32(1) => return n32::INFINITY,
                n32(-1) => return n32::NEG_INFINITY,
                _ => return n32::NAN,
            }
        }
        // I know the div will never overflow unless /0
        n32(self.0 / other.0)
    }
}
impl std::ops::Rem for n32 {
    type Output = n32;
    fn rem(self, other: n32) -> n32 {
        if self.is_nan() || other.is_nan() {
            return n32::NAN;
        }
        if self.is_infinity() {
            return n32::NAN;
        }
        if other.is_infinity() {
            return self.clone();
        }
        if other.is_zero() {
            return n32::NAN;
        }
        n32(self.0 % other.0)
    }
}
impl std::fmt::Display for n32 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.is_nan() {
            return Ok(write!(f, "nan")?);
        }
        if self.is_pos_infinity() {
            return Ok(write!(f, "inf")?);
        }
        if self.is_neg_infinity() {
            return Ok(write!(f, "-inf")?);
        }
        Ok(write!(f, "{}", self.0)?)
    }
}
impl std::fmt::Debug for n32 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        Ok(write!(f, "{}", self.0)?)
    }
}
impl std::fmt::Write for n32 {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        self.0 = s.parse().unwrap();
        Ok(())
    }
}

/// BitReg is a wrapper for AtomicU16
#[derive(Debug, Clone, Default)]
pub struct BitReg(Arc<AtomicU16>);
// if necessary we can employ a macro_rules! impl_atomic_unsigned{...}
// and claiming impl_atomic_unsigned!(AtomicU16, u16);
// I'm lazy to do that <T>, but fix the class as u16 for now.
impl BitReg {
    const BUSYPROMPT: usize = 0;
    const WORK: usize = 1;
    const ERROR: usize = 2;
    pub fn new() -> Self {
        Self(Arc::new(AtomicU16::new(u16::default())))
    }
    pub fn load(&self) -> u16 {
        self.0.load(Ordering::Relaxed)
    }
    pub fn store(&self, val: u16) {
        self.0.store(val, Ordering::Relaxed)
    }
    pub fn clear(&self) {
        self.0.store(u16::default(), Ordering::Relaxed);
    }
    pub fn busyprompt(&self) -> bool {
        self.get_bit(Self::BUSYPROMPT).unwrap()
    }
    pub fn busyprompt_set(&self, value: bool) {
        self.set_bit(Self::BUSYPROMPT, value);
    }
    pub fn busyprompt_toggle(&self) {
        self.toggle_bit(Self::BUSYPROMPT);
    }
    pub fn error(&self) -> bool {
        self.get_bit(Self::ERROR).unwrap()
    }
    pub fn error_set(&self, value: bool) {
        self.set_bit(Self::ERROR, value);
    }
    pub fn error_toggle(&self) {
        self.toggle_bit(Self::ERROR);
    }
    pub fn working(&self) -> bool {
        self.get_bit(Self::WORK).unwrap()
    }
    pub fn working_set(&self, value: bool) {
        self.set_bit(Self::WORK, value);
    }
    pub fn working_toggle(&self) {
        self.toggle_bit(Self::WORK);
    }
    fn classsize() -> usize {
        std::mem::size_of::<u16>() as usize * 8
    }
    fn get_bit(&self, bit: usize) -> Option<bool> {
        if bit < Self::classsize() {
            Some((self.0.load(Ordering::Relaxed) >> bit) & 1 != 0)
        } else {
            None
        }
    }
    fn set_bit(&self, bit: usize, value: bool) {
        if value {
            self.0.store(self.0.load(Ordering::Relaxed) | 1 << bit, Ordering::Relaxed);
        } else {
            self.0.store(self.0.load(Ordering::Relaxed) & !(1 << bit), Ordering::Relaxed);
        }
    }
    fn toggle_bit(&self, bit: usize) {
        self.0.store(self.0.load(Ordering::Relaxed) ^ (1 << bit), Ordering::Relaxed);
    }
    fn toggle_all(&self) {
        self.0.store(self.0.load(Ordering::Relaxed) ^ (1 << Self::classsize() - 1), Ordering::Relaxed);
    }
}

impl std::fmt::Display for BitReg {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let r = self.load();
        // print the bits of the r
        for i in 0..Self::classsize() {
            if r & (1 << i) != 0 {
                write!(f, "1")?;
            } else {
                write!(f, "0")?;
            }
        }
        // write!(f, "{}", self.0.load(Ordering::Relaxed))?;
        Ok(())
    }
}










