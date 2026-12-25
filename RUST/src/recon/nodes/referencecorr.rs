// reference corretion
use serde_json::{Value, Map};

use crate::IO::config::JsonMapExt;
use crate::recon::{CurrentStatus, Dataflow, Prmflow, Status, pipelinelib::PipeLineParam};

pub(crate) fn referencecorrprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
    true
}

pub(crate) fn referencecorrrun(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    crate::recon::pipelinelib::nodestep::run_donothing_node(dataflow, prmflow, status);
    status.jobrunning = false;
}

#[derive(Debug, Clone, Default)]
pub(crate) struct ReferenceCorrParam {
    referencecorr: bool,
    cutscale: f32,
    corrtable: String,
    pub(super) pipeline: PipeLineParam,
}

impl ReferenceCorrParam {
    pub(crate) fn new() -> Self {
        let mut p = Self::default();
        p.cutscale = f32::NAN;
        p
    }
    pub(crate) fn load_from_json(&mut self, src: &Value) {
        let logprefix = Some("[referencecorr] prmlow.pipe.(referencecorr):");
        if let Some(pipeline) = src.get("pipeline") {
            self.pipeline.load_from_json(pipeline, logprefix);
        }
        self.referencecorr = true;
        src.copy_f32_field("cutscale", &mut self.cutscale, Some(f32::NAN),logprefix);
        self.corrtable = "".to_string();
    }
}

