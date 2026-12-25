// do nothing
use serde_json::{Value, Map};

use crate::recon::{CurrentStatus, Dataflow, Prmflow, Status, pipelinelib::PipeLineParam};

pub(crate) fn donothingprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
    true
}

pub(crate) fn donothingrun(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    crate::recon::pipelinelib::nodestep::run_donothing_node(dataflow, prmflow, status);
    status.jobrunning = false;
}

#[derive(Debug, Clone, Default)]
pub(crate) struct DoNothingParam {
    donothing: bool,
    pub(super) pipeline: PipeLineParam,
}

impl DoNothingParam {
    pub(crate) fn new() -> Self {
        Self::default()
    }
    pub(crate) fn load_from_json(&mut self, src: &Value) {
        let logprefix = Some("[donothing] prmlow.pipe.(donothing):");
        if let Some(pipeline) = src.get("pipeline") {
            self.pipeline.load_from_json(pipeline, logprefix);
        }
        self.donothing = true;
    }
}
