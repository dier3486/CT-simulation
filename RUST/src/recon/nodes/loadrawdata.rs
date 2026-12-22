// load raw data
use serde_json::{Value, Map};

use crate::recon::{Dataflow, Prmflow, Status, pipelinelib::PipeLineParam};

pub(crate) fn loadrawdataprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
    true
}

#[derive(Debug, Clone, Default)]
pub(crate) struct LoadRawDataParam {
    loadrawdata: bool,
    corrtable: String,
    pub(super) pipeline: PipeLineParam,
}

impl LoadRawDataParam {
    pub(crate) fn new() -> Self {
        Self::default()
    }
    pub(crate) fn load_from_json(&mut self, src: &Value) {
        let logprefix = Some("[loadrawdata] prmlow.pipe.(loadrawdata):");
        if let Some(pipeline) = src.get("pipeline") {
            self.pipeline.load_from_json(pipeline, logprefix);
        }
        self.loadrawdata = true;
        self.corrtable = "".to_string();
    }
}
