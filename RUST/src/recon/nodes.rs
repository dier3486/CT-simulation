pub mod reconinitial;
pub mod pipelineprepare;
pub mod loadcalitables;
pub mod aircorr;
pub mod referencecorr;
pub mod log2;
pub mod loadrawdata;
pub mod donothing;
pub mod pipelinestuck;

// to use log4rs
use log::{error, info};
use serde_json::{Value, Map};

use crate::recon::{CurrentStatus, Dataflow, Prmflow, Status, StatusNode};
use crate::recon::pipelinelib::PipeLineParam;
use crate::recon::nodes::log2::{log2prepare, log2run, Log2Param};
use crate::recon::nodes::loadrawdata::{loadrawdataprepare, loadrawdatarun, LoadRawDataParam, LoadRawDataBuffer};
use crate::recon::nodes::donothing::{donothingprepare, donothingrun, DoNothingParam};
use crate::recon::nodes::pipelinestuck::{pipelinestuckprepare, pipelinestuckrun, PipelineStuckParam};
use crate::recon::nodes::aircorr::{aircorrprepare, aircorrrun, AirCorrParam};
use crate::recon::nodes::referencecorr::{referencecorrprepare, referencecorrrun, ReferenceCorrParam};
// pub struct ReconNode (String);

// nodes entry point

impl StatusNode{
    pub(crate) fn defaultparam(&self) -> NodeParam {
        match self.reconnode.as_str() {
            "log2" => NodeParam::Log2(Log2Param::default()),
            "loadrawdata" | "readrawdata" | "readraw" => NodeParam::LoadRawData(LoadRawDataParam::default()),
            "donothing" => NodeParam::DoNothing(DoNothingParam::default()),
            "pipelinestuck" => NodeParam::PipelineStuck(PipelineStuckParam::default()),
            "air" | "aircorr" => NodeParam::AirCorr(AirCorrParam::new()),
            "reference" | "referencecorr" => NodeParam::Reference(ReferenceCorrParam::new()),
            _ => NodeParam::None,
        }
    }
    pub(crate) fn corrtable(&self) -> CorrTable {
        match self.reconnode.as_str() {
            "log2" => CorrTable::Log2(Log2CorrTable::default()),
            "air" | "aircorr" => CorrTable::AirCorr(AirCorrCorrTable::default()),
            _ => CorrTable::None,
        }
    }
    pub(crate) fn prepare(&self, dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
        match self.reconnode.as_str() {
            "log2" => log2prepare(dataflow, prmflow, status),
            "loadrawdata" | "readrawdata" | "readraw" => loadrawdataprepare(dataflow, prmflow, status),
            "donothing" => donothingprepare(dataflow, prmflow, status),
            "pipelinestuck" => pipelinestuckprepare(dataflow, prmflow, status),
            "air" | "aircorr" => aircorrprepare(dataflow, prmflow, status),
            "reference" | "referencecorr" => referencecorrprepare(dataflow, prmflow, status),
            _ => true,
            // Note: without prepare is acceptable, just like donothing node.
        }
    }
    pub(crate) fn run(&self, dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
        match self.reconnode.as_str() {
            "log2" => log2run(dataflow, prmflow, status),
            "loadrawdata" | "readrawdata" | "readraw" => loadrawdatarun(dataflow, prmflow, status),
            "donothing" => donothingrun(dataflow, prmflow, status),
            "pipelinestuck" => pipelinestuckrun(dataflow, prmflow, status),
            "air" | "aircorr" => aircorrrun(dataflow, prmflow, status),
            "reference" | "referencecorr" => referencecorrrun(dataflow, prmflow, status),
            _ => {
                crate::recon::pipelinelib::nodestep::run_donothing_node(dataflow, prmflow, status);
            }
        }
        status.jobrunning = false;
    }
}


#[derive(Debug, Clone)]
pub(crate) enum NodeParam {
    Log2(Log2Param),
    LoadRawData(LoadRawDataParam),
    DoNothing(DoNothingParam),
    PipelineStuck(PipelineStuckParam),
    AirCorr(AirCorrParam),
    Reference(ReferenceCorrParam),
    None,
}

impl Default for NodeParam {
    fn default() -> Self {
        Self::None
    }
}

impl NodeParam {
    // load node parameter from json
    pub(crate) fn load_from_json(&mut self, src: &Value) {
        match self {
            NodeParam::Log2(log2) => log2.load_from_json(src),
            NodeParam::LoadRawData(loadrawdata) => loadrawdata.load_from_json(src),
            NodeParam::DoNothing(donothing) => donothing.load_from_json(src),
            NodeParam::PipelineStuck(pipelinestuck) => pipelinestuck.load_from_json(src),
            NodeParam::AirCorr(aircorr) => aircorr.load_from_json(src),
            NodeParam::Reference(reference) => reference.load_from_json(src),
            _ => (),
        }
    }
    // get the pipeline parameter as mutable reference
    pub(crate) fn pipelineprm_asmut(&mut self) -> Option<&mut PipeLineParam> {
        match self {
            NodeParam::Log2(param) => Some(&mut param.pipeline),
            NodeParam::LoadRawData(param) => Some(&mut param.pipeline),
            NodeParam::DoNothing(param) => Some(&mut param.pipeline),
            NodeParam::PipelineStuck(param) => Some(&mut param.pipeline),
            NodeParam::AirCorr(param) => Some(&mut param.pipeline),
            NodeParam::Reference(param) => Some(&mut param.pipeline),
            NodeParam::None => None,
        }
    }
    // get the pipeline parameter as immutable reference
    pub(crate) fn pipelineprm(& self) -> Option<& PipeLineParam> {
        match self {
            NodeParam::Log2(param) => Some(&param.pipeline),
            NodeParam::LoadRawData(param) => Some(&param.pipeline),
            NodeParam::DoNothing(param) => Some(&param.pipeline),
            NodeParam::PipelineStuck(param) => Some(&param.pipeline),
            NodeParam::AirCorr(param) => Some(&param.pipeline),
            NodeParam::Reference(param) => Some(&param.pipeline),
            NodeParam::None => None,
        }
    }
}

#[derive(Debug)]
pub(crate) enum NodeBuffer {
    LoadRawData(LoadRawDataBuffer),
    None,
}

impl Default for NodeBuffer {
    fn default() -> Self {
        Self::None
    }
}

// pub(crate) trait NodePrmPipeline {
//     fn pipeline(&mut self) -> Option<&mut PipeLineParam>;
// }

// impl NodePrmPipeline for NodeParam {
//     fn pipeline(&mut self) -> Option<&mut PipeLineParam> {
//         match self {
//             NodeParam::Log2(param) => Some(&mut param.pipeline),
//             NodeParam::LoadRawData(param) => Some(&mut param.pipeline),
//             NodeParam::DoNothing(param) => Some(&mut param.pipeline),
//             NodeParam::AirCorr(param) => Some(&mut param.pipeline),
//             NodeParam::Reference(param) => Some(&mut param.pipeline),
//             NodeParam::None => None,
//         }
//     }
// }

#[derive(Debug, Clone)]
pub(super) enum CorrTable {
    Log2(Log2CorrTable),
    AirCorr(AirCorrCorrTable),
    None,
}

impl Default for CorrTable {
    fn default() -> Self {
        Self::None
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct Log2CorrTable {
    log2corrtable: bool,
    // TBC
}

#[derive(Debug, Clone, Default)]
pub(super) struct AirCorrCorrTable {
    aircorrcorrtable: bool,
    // TBC
}