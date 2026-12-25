// pipeline stuck
use serde_json::{Value, Map};

use crate::recon::{CurrentStatus, Dataflow, Prmflow, Status, pipelinelib::PipeLineParam};

pub(crate) fn pipelinestuckprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
    true
}

pub(crate) fn pipelinestuckrun(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    // sink node: consume the current pool and produce no output
    crate::recon::pipelinelib::nodestep::run_donothing_node(dataflow, prmflow, status);
    status.jobrunning = false;
}

#[derive(Debug, Clone, Default)]
pub(crate) struct PipelineStuckParam {
    pipelinestuck: bool,
    pub(super) pipeline: PipeLineParam,
}

impl PipelineStuckParam {
    pub(crate) fn new() -> Self {
        Self::default()
    }
    pub(crate) fn load_from_json(&mut self, src: &Value) {
        let logprefix = Some("[pipelinestuck] prmlow.pipe.(pipelinestuck):");
        if let Some(pipeline) = src.get("pipeline") {
            self.pipeline.load_from_json(pipeline, logprefix);
        }
        self.pipelinestuck = true;
    }
}
