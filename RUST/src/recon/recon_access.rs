use std::fmt::{Debug, Pointer};
use std::io::{self, Write};
use std::sync::Arc;
use std::thread;

// to use log4rs
use log::{error, info, trace, warn};



// pub
use crate::recon::nodes::reconinitial::reconinitial;
use crate::recon::nodes::loadcalitables::loadcalitables;
use crate::recon::nodes::pipelineprepare::pipelineprepare;
use crate::recon::{Dataflow, Status, Prmflow, StatusPipeLine};
use serde_json::Value;
use std::time::Instant;

pub fn recon_access(mut dataflow: Arc<Dataflow>, mut prmflow: Arc<Prmflow>, status: &mut Status) {
    info!("Recon Series: {}", status.series_index + 1);

    // call initial node
    status.nodename = "initial".to_string();
    reconinitial(Arc::make_mut(&mut prmflow), status);
    // test
    // println!("status: {:#?}", status);
    // pipelineconsole
    if pipelineconsole(status, 0.0) {
        // error?
        return;
    }
    // disp job information
    info!("Recon job: <protocol> {}", prmflow.protocol.protocolname);

    // load calibration tables
    status.nodename = "loadcorrs".to_string();
    let t0 = Instant::now();
    loadcalitables(Arc::make_mut(&mut prmflow), status);
    let timecost = t0.elapsed().as_secs_f32() * 1000.0;
    if pipelineconsole(status, timecost) {
        return;
    }

    // pipeline prepare
    status.nodename = "pipelineprepare".to_string();
    pipelineprepare(Arc::make_mut(&mut dataflow), Arc::make_mut(&mut prmflow), status);
    // if pipelineconsole(status, 0.0) {
    //     println!("loadrawdata viewread={}", prmflow.raw.viewread);
    //     crate::recon::pipelinelib::nodestep::print_pool_points(&dataflow);
    //     return;
    // }

    // test, just call  the readrawdata node once
    status.nodename = "readrawdata".to_string();
    let currentjob = Arc::clone(status.currentjob.first().unwrap());
    {
        let mut job = currentjob.lock().unwrap();
        job.nodename = status.nodename.clone();
    }
    let dataflow_job = Arc::clone(&dataflow);
    let prmflow_job = Arc::clone(&prmflow);
    let handle = thread::spawn(move || {
        let mut currentjob = currentjob.lock().unwrap();
        crate::recon::nodes::loadrawdata::loadrawdatarun(&dataflow_job, &prmflow_job, &mut currentjob);
    });
    handle.join().unwrap();



    // // serial kick-off for this prio/post job; parallel dispatch waits
    // let mut steps = 0;
    // while steps < 512 {
    //     let Some(nodename) = next_ready_node(status) else {
    //         break;
    //     };
    //     status.nodename = nodename.clone();
    //     status.currentjob = crate::recon::CurrentStatus::default();
    //     let reconnode = status
    //         .pipeline
    //         .get_node(&nodename)
    //         .cloned();
    //     let t0 = Instant::now();
    //     if let Some(node) = reconnode {
    //         if let Some(job) = status.currentjob.first() {
    //             let mut currentjob = job.lock().unwrap();
    //             node.run(
    //                 &dataflow,
    //                 &prmflow,
    //                 &mut currentjob,
    //             );
    //         }
    //     }
    //     let timecost = t0.elapsed().as_secs_f32() * 1000.0;
    //     if matches!(status.jobdone, 1 | 2 | 4 | 5) {
    //         crate::recon::pipelinelib::nodestep::recycle_node_pool(&dataflow, status);
    //     }
    //     if pipelineconsole(status, timecost) {
    //         break;
    //     }
    //     steps += 1;
    // }

    // println!("loadrawdata viewread={}", prmflow.raw.viewread);
    // crate::recon::pipelinelib::nodestep::print_pool_points(&dataflow);

    // // print the members in prmflow.corrtable
    // println!("prmflow.corrtable members ({}):", prmflow.corrtable.len());
    // print_js_members(&prmflow.corrtable);


}

// fn print_pipeline(pipeline: &StatusPipeLine) {
//     println!("pipeline: {:#?}", pipeline);
// }

fn print_js_members(jsmap: &serde_json::Map<String, Value>) {
    for (nodename, member) in jsmap {
        println!("  [{}]", nodename);
        match member.as_object() {
            Some(obj) => {
                for (name, value) in obj {
                    println!("    {}: {}", name, js_member_summary(value));
                }
            }
            None => println!("    {}", js_member_summary(member)),
        }
    }
}

fn js_member_summary(value: &Value) -> String {
    match value {
        Value::Null => "null".to_string(),
        Value::Bool(flag) => flag.to_string(),
        Value::Number(num) => num.to_string(),
        Value::String(text) => text.clone(),
        Value::Array(items) => format!("Array[{}]", items.len()),
        Value::Object(obj) => format!(
            "Object{{{}}}",
            obj.keys().cloned().collect::<Vec<_>>().join(", ")
        ),
    }
}

fn next_ready_node(status: &Status) -> Option<String> {
    let mut best: Option<(i32, String)> = None;
    for (name, index) in status.pipeline.pipelinehash.iter() {
        let node = &status.pipeline.nodes[*index];
        if node.sleeping || name == "NULL" {
            continue;
        }
        match &best {
            Some((priority, _)) if node.priority <= *priority => {}
            _ => best = Some((node.priority, name.clone())),
        }
    }
    best.map(|(_, name)| name)
}

fn pipelineconsole(status: &mut Status, current_timecost: f32) -> bool {
    // show error
    if jobdonelog(status.jobdone, status.errorcode, &status.errormessage, &status.nodename, current_timecost) {
        return true;
    }

    // afternodedone
    if afternodedone(status, current_timecost) {
        // error in afternodedone
        error!("Recon access: pipelineconsol failed due to [{}], Error: {}", status.nodename, status.errormessage);
        return true;
    }

    // new next node (TODO: listening the idle threads ...)

    // reset the jobdone
    status.jobdone = 0;
    // ok
    false
}


fn afternodedone(status: &mut Status, current_timecost: f32) -> bool {

    let nodename = status.nodename.clone();
    let Some(index) = status.pipeline.pipelinehash.get(&nodename).copied() else {
        match nodename.as_str() {
            "initial" | "loadcorr" | "loadcorrs" | "pipelineprepare" | "pipelinerestart" | "pipelinedestroy" | 
            "pipelinestuck" => {
                return false;
            }
            _ => {
                error!("Recon access: [{}], Node not found in pipeline", nodename);
                return true;
            }
        }
    };
    // copy the jobdone and walltime to the pipeline
    status.pipeline.nodes[index].jobdone = status.jobdone;
    status.pipeline.nodes[index].walltime += current_timecost;

    // status.jobdone=1:     normally done, to recycle and wake up next node, sleep (compatible with non-pineline nodes)
    // status.jobdone=2:     partly done, to recycle and wake up next node, keep waking
    // status.jobdone=3:     passed, sleep
    // status.jobdone=4:     technically passed, to recycle, sleep
    // status.jobdone=5:     skipping done, to recycle and wake up next node, sleep, just done but show up 'skipped'
    // status.jobdone=6:     stucking (due to output pool), wake up next node, keep waking
    // status.jobdone=7:     technically done, but do not wake up next node, keep waking (will be called again)

    // let nextnode = status.pipeline.nodes[*index].nextnode.clone();
    match status.jobdone {
        // normally done or skipping done
        1 | 5 => {
            // wake up next node
            status.pipeline.wakeup_next_node(index);
            // sleep
            status.pipeline.sleep_node(index);
            // recycle (TODO: in dataflow)

        }
        // partly done
        2 => {
            // wake up next node
            status.pipeline.wakeup_next_node(index);
            // keep waking
            // recycle (TODO: in dataflow)
        }
        // passed
        3 => {
            // do not wake up next node
            // sleep
            status.pipeline.nodes[index].sleeping = true;
            // need not recycle
            // check stuck (in passing)
            if status.pipeline.check_stuck(index) {
                status.jobdone = 0;
                status.errorcode = 209;
                status.errormessage = "pipeline stucked!".to_string();
                error!("Recon access: Pipeline stucked due to node [{}].", nodename);
                return true;
            } 
            // else {
            //     // piepline not stucked though the node is.
            //     info!("Recon access: Pipeline conitnue under node [{}] in stucked.", nodename);
            //     // We hope the stucked node can be released by the post nodes before the piepline be stucked.
            //     // If not, the previous nodes will be stucked, more and more until the piepline be stucked 
            //     // and catched by the check_stuck.
            // }
        }
        // technically passed
        4 => {
            // DO NOT wake up next node
            // recycle (TODO: in dataflow)
            // sleep
            status.pipeline.nodes[index].sleeping = true;
        }
        // skipping done is same as normally done
        // stucking
        6 => {
            // wake up next node
            status.pipeline.wakeup_next_node(index);
            // need not recycle
            // keep waking
            status.pipeline.nodes[index].sleeping = false;
        }
        // call me again
        7 => {
            // DO NOT wake up next node
            // need not recycle
            // keep waking
            status.pipeline.nodes[index].sleeping = false;
        }
        _ => {
            status.errorcode = 209;
            status.errormessage = "wrong jobdone flag!".to_string();
            return true;
        }
    }
    false
}

fn jobdonelog(jobdone: usize, errorcode: i32, errormessage: &str, nodename: &str, timecost: f32) -> bool {
    if errorcode != 0 {
        if !errormessage.is_empty() {
            error!("Recon access: [{}], Error: {}", nodename, errormessage);
        }
        else {
            error!("Recon access: [{}], Error: Unknown", nodename);
        }
    }

    match jobdone {
        0 => {
            info!("Recon access: [{}], job failed, time cost: {:.2}ms", nodename, timecost);
            if errorcode ==0 && errormessage.is_empty() {
                warn!("Did you forget to show jobdone after work?");
            }
            return true;
        }
        1 => info!("Recon access: [{}], done, time cost: {:.2}ms", nodename, timecost),
        2 => info!("Recon access: [{}], partly done, time cost: {:.2}ms", nodename, timecost),
        3 => info!("Recon access: [{}], passed, time cost: {:.2}ms", nodename, timecost),
        4 => info!("Recon access: [{}], technically passed, time cost: {:.2}ms", nodename, timecost),
        5 => info!("Recon access: [{}], skipped, time cost: {:.2}ms", nodename, timecost),
        6 => info!("Recon access: [{}], stucked!!!, time cost: {:.2}ms", nodename, timecost),
        7 => info!("Recon access: [{}], call me again, time cost: {:.2}ms", nodename, timecost),
        _ => {
            info!("Recon access: [{}], unknown jobdone flag {}, time cost: {:.2}ms", nodename, jobdone, timecost);
            return true;
        },
    }
    false
}

impl StatusPipeLine {
    // wake up next node
    fn wakeup_next_node(&mut self, index: usize) {
        let nextname = self.nodes[index].nextnode.clone();
        if let Some(nextnode_index) = self.pipelinehash.get(&nextname).copied() {
            self.nodes[nextnode_index].sleeping = false;
        }
    }

    // sleep node
    fn sleep_node(&mut self, index: usize) {
        self.nodes[index].sleeping = true;
    }

    // check stuck
    /* matlab:
        if strcmpi(prevnode, 'NULL') || status.pipeline.(prevnode).jobdone == 6
            % 3+6 means stucked
            status.jobdone = 0;
            status.errorcode = 209;
            status.errormsg = 'pipeline stucked!';
        end
    */
    fn check_stuck(&mut self, index: usize) -> bool {
        let prevnode = self.nodes[index].prevnode.clone();
        if let Some(prevnode_index) = self.pipelinehash.get(&prevnode).copied() {
            if self.nodes[prevnode_index].jobdone == 6 {
                return true;
            }
        } else {
            // I know the prevnode is "NULL"
            return true;
        }
        false
    }
}