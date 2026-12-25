// air corretion
use serde_json::{Value, Map};

use crate::recon::{CurrentStatus, Dataflow, Prmflow, Status, pipelinelib::PipeLineParam};

pub(crate) fn aircorrprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
    true
}

pub(crate) fn aircorrrun(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    crate::recon::pipelinelib::nodestep::run_donothing_node(dataflow, prmflow, status);
    status.jobrunning = false;
}

#[derive(Debug, Clone, Default)]
pub(crate) struct AirCorrParam {
    aircorr: bool,
    corrtable: String,
    pub(super) pipeline: PipeLineParam,
}

impl AirCorrParam {
    pub(crate) fn new() -> Self {   
        Self::default()
    }
    pub(crate) fn load_from_json(&mut self, src: &Value) {
        let logprefix = Some("[aircorr] prmlow.pipe.(aircorr):");
        if let Some(pipeline) = src.get("pipeline") {
            self.pipeline.load_from_json(pipeline, logprefix);
        }
        self.aircorr = true;
        self.corrtable = "".to_string();
    }
}