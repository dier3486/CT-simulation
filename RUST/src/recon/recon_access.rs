use std::fmt::{Debug, Pointer};
use std::io::{self, Write};
use std::sync::Arc;
use std::thread;
use std::time::{Duration, Instant};

// to use log4rs
use log::{error, info, trace, warn};



// pub
use crate::recon::nodes::reconinitial::reconinitial;
use crate::recon::nodes::loadcalitables::loadcalitables;
use crate::recon::nodes::pipelineprepare::pipelineprepare;
use crate::recon::pipelinelib::threadpool::ThreadPool;
use crate::recon::{CurrentStatus, Dataflow, Status, Prmflow, StatusPipeLine};
use serde_json::Value;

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

    let maxthreads = status.currentjob.len();
    if maxthreads == 0 {
        error!("Recon access: currentjob slots are empty");
        status.jobdone = 0;
        status.errorcode = 209;
        status.errormessage = "currentjob slots are empty".to_string();
        return;
    }
    let mut threadpool = ThreadPool::new(maxthreads);
    let mut dispatched = vec![false; maxthreads];
    let mut job_t0: Vec<Option<Instant>> = vec![None; maxthreads];
    let mut pending_recycle: Vec<(String, String)> = Vec::new();

    loop {
        flush_pending_recycle(&dataflow, status, &mut pending_recycle);
        let mut any_busy = false;
        for i in 0..maxthreads {
            let Ok(job) = status.currentjob[i].try_lock() else {
                any_busy = true;
                continue;
            };
            if job.jobrunning {
                any_busy = true;
                continue;
            }
            if !dispatched[i] {
                continue;
            }
            status.nodename = job.nodename.clone();
            status.jobdone = job.jobdone;
            status.errorcode = job.errorcode;
            status.errormessage = job.errormessage.clone();
            drop(job);
            dispatched[i] = false;
            if let Some(index) = status.pipeline.pipelinehash.get(&status.nodename).copied() {
                status.pipeline.nodes[index].running = false;
            }
            let timecost = job_t0[i]
                .take()
                .map(|t0| t0.elapsed().as_secs_f32() * 1000.0)
                .unwrap_or(0.0);
            if matches!(status.jobdone, 1 | 2 | 4 | 5) {
                try_recycle_node_inputs(&dataflow, status, &mut pending_recycle);
            }
            if pipelineconsole(status, timecost) {
                dataflow.print_pool_points_of("loadrawdata", "loadrawdata");
                dataflow.print_pool_points_of("loadrawdata", "Log2");
                dataflow.print_pool_points_of("Log2", "Air");
                dataflow.print_pool_points_of("Air", "Reference");
                dataflow.print_pool_points_of("Reference", "pipelinestuck");
                threadpool.stop();
                return;
            }
        }
        flush_pending_recycle(&dataflow, status, &mut pending_recycle);

        for i in 0..maxthreads {
            if dispatched[i] {
                any_busy = true;
                continue;
            }
            let Ok(job) = status.currentjob[i].try_lock() else {
                any_busy = true;
                continue;
            };
            if job.jobrunning {
                any_busy = true;
                continue;
            }
            drop(job);

            let Some(nodename) = next_ready_node(status) else {
                break;
            };
            let Some(node) = status.pipeline.get_node(&nodename).cloned() else {
                break;
            };
            {
                let mut job = status.currentjob[i].lock().unwrap();
                *job = CurrentStatus::default();
                job.nodename = nodename.clone();
                job.nextnode = status.pipeline.get_next_nodename(&nodename);
                job.jobrunning = true;
            }
            if let Some(index) = status.pipeline.pipelinehash.get(&nodename).copied() {
                status.pipeline.nodes[index].running = true;
            }
            dispatched[i] = true;
            job_t0[i] = Some(Instant::now());
            any_busy = true;
            info!("Recon access: dispatch [{}] slot {}", nodename, i);

            let dataflow_job = Arc::clone(&dataflow);
            let prmflow_job = Arc::clone(&prmflow);
            let currentjob = Arc::clone(&status.currentjob[i]);
            threadpool.execute(move || {
                let mut job = currentjob.lock().unwrap();
                node.run(&dataflow_job, &prmflow_job, &mut job);
                if job.jobrunning {
                    let nodename = job.nodename.clone();
                    job.Err(
                        209,
                        format!("[{}] forgot to set jobrunning=false", nodename),
                    );
                    job.jobrunning = false;
                }
            });
        }

        if !pending_recycle.is_empty() {
            any_busy = true;
        }
        if !any_busy && next_ready_node(status).is_none() {
            status.seriesdone = true;
            break;
        }
        if any_busy {
            thread::sleep(Duration::from_millis(1));
        }
    }
    threadpool.stop();

    dataflow.print_pool_points_of("loadrawdata", "loadrawdata");
    dataflow.print_pool_points_of("loadrawdata", "Log2");
    dataflow.print_pool_points_of("Log2", "Air");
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

fn node_is_running(status: &Status, name: &str) -> bool {
    status
        .pipeline
        .pipelinehash
        .get(name)
        .map(|index| status.pipeline.nodes[*index].running)
        .unwrap_or(false)
}

fn writer_idle(status: &Status, writer: &str, reader: &str) -> bool {
    writer == reader || !node_is_running(status, writer)
}

fn set_recyclewaiting(status: &mut Status, names: &[String], waiting: bool) {
    for name in names {
        if let Some(index) = status.pipeline.pipelinehash.get(name).copied() {
            status.pipeline.nodes[index].recyclewaiting = waiting;
        }
    }
}

fn enqueue_pending(pending: &mut Vec<(String, String)>, key: (String, String)) {
    if !pending.iter().any(|k| *k == key) {
        pending.push(key);
    }
}

fn try_recycle_node_inputs(
    dataflow: &Dataflow,
    status: &mut Status,
    pending: &mut Vec<(String, String)>,
) {
    let nodename = status.nodename.clone();
    for key in crate::recon::pipelinelib::nodestep::owner_input_keys(dataflow, &nodename) {
        if writer_idle(status, &key.0, &key.1) {
            crate::recon::pipelinelib::nodestep::recycle_bound_set(dataflow, &key);
        } else {
            let writers = crate::recon::pipelinelib::nodestep::bound_set_writers(dataflow, &key);
            set_recyclewaiting(status, &writers, true);
            enqueue_pending(pending, key);
        }
    }
}

fn flush_pending_recycle(
    dataflow: &Dataflow,
    status: &mut Status,
    pending: &mut Vec<(String, String)>,
) {
    let mut keep = Vec::new();
    let mut flushed_writers: Vec<String> = Vec::new();
    for key in pending.drain(..) {
        if writer_idle(status, &key.0, &key.1) {
            let writers = crate::recon::pipelinelib::nodestep::bound_set_writers(dataflow, &key);
            crate::recon::pipelinelib::nodestep::recycle_bound_set(dataflow, &key);
            for writer in writers {
                if !flushed_writers.iter().any(|w| w == &writer) {
                    flushed_writers.push(writer);
                }
            }
        } else {
            keep.push(key);
        }
    }
    *pending = keep;
    for writer in flushed_writers {
        let still_waiting = pending.iter().any(|key| {
            crate::recon::pipelinelib::nodestep::bound_set_writers(dataflow, key)
                .iter()
                .any(|w| w == &writer)
        });
        if !still_waiting {
            set_recyclewaiting(status, &[writer], false);
        }
    }
}

fn next_ready_node(status: &Status) -> Option<String> {
    let mut best: Option<(i32, String)> = None;
    for (name, index) in status.pipeline.pipelinehash.iter() {
        let node = &status.pipeline.nodes[*index];
        if node.sleeping || node.running || node.recyclewaiting || name == "NULL" {
            continue;
        }
        // let a jobdone=6 writer retry before its consumer runs (avoids empty pass / 3+6)
        let prevname = &node.prevnode;
        if prevname != "NULL" {
            if let Some(prev_index) = status.pipeline.pipelinehash.get(prevname).copied() {
                let prev = &status.pipeline.nodes[prev_index];
                if prev.jobdone == 6 && !prev.sleeping && !prev.running && !prev.recyclewaiting {
                    continue;
                }
            }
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
            let prev = &self.nodes[prevnode_index];
            // parallel: prev jobdone=6 is stale if it is still running or waiting recycle
            if prev.jobdone == 6 && !prev.running && !prev.recyclewaiting {
                return true;
            }
        } else {
            // I know the prevnode is "NULL"
            return true;
        }
        false
    }
}
