// nodepriostep / nodepoststep and the pool helpers they call.
use log::{error, info};
use rand::Rng;
use std::thread;
use std::time::Duration;

use crate::recon::pipelinelib::PipeLineParam;
use crate::recon::{
    n32, CurrentStatus, Dataflow, PipePool, PoolData, Prmflow, RawData, RawHead, Status,
};

fn n32_i32(v: n32) -> i32 {
    if v.is_pos_infinity() {
        i32::MAX / 4
    } else if v.is_neg_infinity() {
        i32::MIN / 4
    } else if v.is_nan() {
        0
    } else {
        v.get().unwrap_or(0)
    }
}

fn i32_n32(v: i32) -> n32 {
    n32::new(v)
}

fn nodetype_tail(nodetype: &str) -> &str {
    // MATLAB: nodetype(3:end) skips the first 2 chars of "H-H.0.N"
    if nodetype.eq_ignore_ascii_case("NULL") || nodetype.len() < 3 {
        "NULL"
    } else {
        &nodetype[2..]
    }
}

fn pool_key(nodename: &str, pipeline: &crate::recon::StatusPipeLine, current: bool) -> (String, String) {
    if current {
        let prev = pipeline.get_prev_nodename(&nodename.to_string());
        if prev == "NULL" {
            (nodename.to_string(), nodename.to_string())
        } else {
            (prev, nodename.to_string())
        }
    } else {
        let next = pipeline.get_next_nodename(&nodename.to_string());
        if next == "NULL" {
            (nodename.to_string(), nodename.to_string())
        } else {
            (nodename.to_string(), next)
        }
    }
}

fn pool_arc(dataflow: &Dataflow, key: &(String, String)) -> Option<std::sync::Arc<std::sync::Mutex<PipePool>>> {
    dataflow.pipepool.get(key).and_then(|pools| pools.first().cloned())
}

fn current_pool_key(dataflow: &Dataflow, nodename: &str) -> (String, String) {
    dataflow
        .pipepool
        .keys()
        .find(|(write, read)| read == nodename && write != nodename)
        .cloned()
        .unwrap_or_else(|| (nodename.to_string(), nodename.to_string()))
}

fn nextnode_of(dataflow: &Dataflow, status: &CurrentStatus) -> String {
    if !status.nextnode.is_empty() && status.nextnode != "NULL" {
        return status.nextnode.clone();
    }
    dataflow
        .pipepool
        .keys()
        .find(|(write, read)| write == &status.nodename && read != &status.nodename)
        .map(|(_, read)| read.clone())
        .unwrap_or_else(|| "NULL".to_string())
}

fn pipeprm_of<'a>(prmflow: &'a Prmflow, nodename: &str) -> Option<&'a PipeLineParam> {
    prmflow.pipe.nodes.get(nodename).and_then(|n| n.pipelineprm())
}

pub(crate) fn nodepriostep(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    let nodename = status.nodename.clone();
    status.torunpoststep = true;
    status.topass = false;

    let Some(pipeprm) = pipeprm_of(prmflow, &nodename).cloned() else {
        status.jobdone = 1;
        return;
    };

    if !pipeprm.priostep {
        status.pipeline.readnumber = 0;
        status.pipeline.writenumber = 0;
        status.pipeline.newAvail = 0;
        status.jobdone = 1;
        return;
    }

    let curr_key = current_pool_key(dataflow, &nodename);
    let nextnode = nextnode_of(dataflow, status);
    let next_key = if nextnode == "NULL" {
        None
    } else {
        Some((nodename.clone(), nextnode.clone()))
    };

    let Some(curr_arc) = pool_arc(dataflow, &curr_key) else {
        status.jobdone = 1;
        return;
    };
    let next_arc = next_key.as_ref().and_then(|key| pool_arc(dataflow, key));

    {
        let mut currpool = curr_arc.lock().unwrap();
        let mut next_guard = next_arc.as_ref().map(|arc| arc.lock().unwrap());
        poolpriostep(
            &mut currpool,
            next_guard.as_deref_mut(),
            &pipeprm,
            status,
        );
    }

    if status.jobdone == 0 {
        status.errormessage = format!(
            "Priostep of node {} error due to {}",
            nodename, status.errormessage
        );
        status.topass = true;
        return;
    }
    if status.jobdone == 3 || status.jobdone == 6 {
        status.topass = true;
    }

    status.nextnode = nextnode.clone();
    let carrynode = if let Some(next_arc) = next_arc.as_ref() {
        let nextpool = next_arc.lock().unwrap();
        if nextpool.iscarried {
            nextpool.carrynode_matlab.clone()
        } else {
            nextnode.clone()
        }
    } else {
        nextnode.clone()
    };
    status.carrynode = carrynode.clone();

    if pipeprm.kernellevel == 0 && !pipeprm.iscarried {
        let datatoread = status.pipeline.readnumber;
        if datatoread > 0 {
            if let Some(next_arc) = next_arc.as_ref() {
                let carry_arc = {
                    let nextpool = next_arc.lock().unwrap();
                    if nextpool.iscarried {
                        pool_arc(
                            dataflow,
                            &(nextpool.carrypool.0.clone(), nextpool.carrypool.1.clone()),
                        )
                        .unwrap_or_else(|| next_arc.clone())
                    } else {
                        next_arc.clone()
                    }
                };
                let writenum = {
                    let currpool = curr_arc.lock().unwrap();
                    if std::sync::Arc::ptr_eq(next_arc, &carry_arc) {
                        let mut nextpool = next_arc.lock().unwrap();
                        let next_meta = nextpool.clone();
                        pooldatacopy(
                            &currpool,
                            &next_meta,
                            &mut nextpool,
                            datatoread,
                            &pipeprm.outputmethod,
                        )
                    } else {
                        let nextpool = next_arc.lock().unwrap();
                        let mut carrypool = carry_arc.lock().unwrap();
                        pooldatacopy(
                            &currpool,
                            &nextpool,
                            &mut carrypool,
                            datatoread,
                            &pipeprm.outputmethod,
                        )
                    }
                };
                if datatoread != writenum {
                    status.Err(-301, "The data copy in prio-step was stucked!");
                    status.topass = true;
                }
            }
        }
    }
}

pub(crate) fn nodepoststep(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    let nodename = status.nodename.clone();
    // println!("nodename: {}", nodename);
    let Some(pipeprm) = pipeprm_of(prmflow, &nodename) else {
        return;
    };
    // println!("pipeprm: {:#?}", pipeprm);
    if !pipeprm.poststep || !status.torunpoststep {
        return;
    }

    let nextnode = nextnode_of(dataflow, status);
    let curr_key = current_pool_key(dataflow, &nodename);
    let next_key = if nextnode == "NULL" {
        None
    } else {
        Some((nodename.clone(), nextnode.clone()))
    };
    let Some(curr_arc) = pool_arc(dataflow, &curr_key) else {
        return;
    };
    let next_arc = next_key.as_ref().and_then(|key| pool_arc(dataflow, key));

    if let Some(next_arc) = next_arc.as_ref() {
        if status.pipeline.isshotstart {
            next_arc.lock().unwrap().isshotstart = false;
        }
    }

    let readnumber = status.pipeline.readnumber;
    let writenumber = status.pipeline.writenumber;
    let new_avail = status.pipeline.newAvail;
    let nexpand = status.pipeline.Nexpand;

    {
        let mut currpool = curr_arc.lock().unwrap();
        movepointsaftercopy_curr(&mut currpool, readnumber);
        if !currpool.circulatemode {
            let poolsize = n32_i32(currpool.poolsize);
            if n32_i32(currpool.ReadPoint) > poolsize {
                status.Err(310, format!("The pool {}(1) overflowed in reading.", nodename));
            }
        }
    }
    // print the pool points of currpool
    // dataflow.print_pool_points_of(&nodename, &curr_key.0);

    
    if let Some(next_arc) = next_arc.as_ref() {
        let mut nextpool = next_arc.lock().unwrap();
        movepointsaftercopy_next(&mut nextpool, writenumber, new_avail);
        if !nextpool.circulatemode {
            let poolsize = n32_i32(nextpool.poolsize);
            if n32_i32(nextpool.WritePoint) + nexpand > poolsize {
                status.Err(310, format!("The pool {}(1) overflowed in writing.", nextnode));
            }
        }
    }
}

fn movepointsaftercopy_curr(currpool: &mut PipePool, readnumber: i32) {
    currpool.ReadPoint = i32_n32(n32_i32(currpool.ReadPoint) + readnumber);
    currpool.ReadViewindex = i32_n32(n32_i32(currpool.ReadViewindex) + readnumber);
}

fn movepointsaftercopy_next(nextpool: &mut PipePool, writenumber: i32, new_avail: i32) {
    nextpool.prevWritePoint = nextpool.WritePoint;
    nextpool.WritePoint = i32_n32(n32_i32(nextpool.WritePoint) + writenumber);
    let write_closing = n32_i32(nextpool.WritePoint) - n32_i32(nextpool.WriteEnd);
    if writenumber != 0 && write_closing == 1 {
        nextpool.WriteStuck = true;
    }
    nextpool.AvailPoint = i32_n32(n32_i32(nextpool.AvailPoint) + new_avail);
}

fn poolpriostep(
    currpool: &mut PipePool,
    mut nextpool: Option<&mut PipePool>,
    pipeprm: &PipeLineParam,
    status: &mut CurrentStatus,
) {
    let nodetype = nodetype_tail(&pipeprm.nodetype);
    let lcurr = pipeprm.viewrely;
    let l = pipeprm.viewrely_out;
    let mut e = pipeprm.viewextra;
    let q = pipeprm.viewrescale;
    let nexp = pipeprm.viewexpand;

    if let Some(next) = nextpool.as_deref() {
        if next.WriteStuck {
            status.pipeline.readnumber = 0;
            status.pipeline.writenumber = 0;
            status.pipeline.newAvail = 0;
            status.jobdone = 6;
            info!(
                "[{}] priostep jobdone=6 next WriteStuck WP={} WE={} RP={} AP={}",
                status.nodename,
                n32_i32(next.WritePoint),
                n32_i32(next.WriteEnd),
                n32_i32(currpool.ReadPoint),
                n32_i32(currpool.AvailPoint)
            );
            return;
        }
    }

    let flag_ah = nextpool
        .as_deref()
        .map(|next| !next.circulatemode && currpool.circulatemode)
        .unwrap_or(false);
    if flag_ah {
        e = (-l.0, -l.1);
    }

    status.pipeline.isshotstart = if let Some(next) = nextpool.as_deref() {
        next.isshotstart
    } else {
        currpool.ReadPoint == currpool.ReadStart
    };

    if status.pipeline.isshotstart {
        currpool.recycled = false;
        let ns_curr = n32_i32(currpool.ReadEnd) - n32_i32(currpool.ReadStart) + 1;
        let mut ns_in = if q.1 == 0 { 0 } else { ns_curr * q.0 / q.1 };
        if flag_ah {
            ns_in += l.0 + l.1;
        }
        let ns_out = ns_in + e.0 + e.1;

        if let Some(next) = nextpool.as_deref_mut() {
            if next.circulatemode {
                if pipeprm.iscarried {
                    next.WriteStart = currpool.ReadStart;
                } else if !next.WriteStart.is_finite() {
                    next.WriteStart = n32::ZERO;
                }
                match nodetype {
                    "A.0.N" | "A.0.G" | "A.0.S" => {
                        next.ReadStart = i32_n32(n32_i32(next.WriteStart) + l.0);
                    }
                    "A.1.N" | "A.1.G" => {
                        next.ReadStart = i32_n32(n32_i32(next.WriteStart) + l.0 + l.1);
                    }
                    "A.1.S" => {
                        next.ReadStart = next.WriteStart;
                    }
                    "NULL" => {}
                    other => {
                        nodetype_error(status, other);
                        return;
                    }
                }
                let poolsize = n32_i32(next.poolsize).max(1);
                next.WriteStart = i32_n32(n32_i32(next.WriteStart).rem_euclid(poolsize));
                next.ReadStart = i32_n32(n32_i32(next.ReadStart).rem_euclid(poolsize));
            } else {
                match nodetype {
                    "H.0.N" | "H.0.G" | "H.0.S" => {
                        if pipeprm.iscarried {
                            next.WriteStart = currpool.ReadStart;
                            if n32_i32(next.WriteStart) < 0.max(e.0) {
                                status.Err(-303, "can not carry the node due to viewextra.");
                                return;
                            }
                        } else {
                            next.WriteStart = i32_n32(0.max(e.0));
                        }
                        next.ReadStart = i32_n32(n32_i32(next.WriteStart) - e.0);
                    }
                    "H.1.N" | "H.1.G" => {
                        next.WriteStart = i32_n32(e.0 - l.1);
                        next.ReadStart = n32::ZERO;
                    }
                    "H.1.S" => {
                        next.WriteStart = i32_n32(e.0 + l.0);
                        next.ReadStart = n32::ZERO;
                    }
                    "NULL" => {}
                    other => {
                        nodetype_error(status, other);
                        return;
                    }
                }
            }

            if next.circulatemode {
                next.WriteEnd = i32_n32(n32_i32(next.WriteStart) + ns_in - 1);
                next.ReadEnd = i32_n32(n32_i32(next.ReadStart) + ns_out - 1);
            } else {
                match nodetype {
                    "H.0.N" | "H.0.G" | "H.0.S" | "H.1.N" | "H.1.G" => {
                        next.WriteEnd = i32_n32(n32_i32(next.WriteStart) + ns_in - 1);
                    }
                    "H.1.S" => {
                        next.WriteEnd = i32_n32(n32_i32(next.WriteStart) + ns_in - 1 - l.0 - l.1);
                    }
                    "NULL" => {}
                    other => {
                        nodetype_error(status, other);
                        return;
                    }
                }
                next.ReadEnd = i32_n32(n32_i32(next.ReadStart) + ns_out - 1);
            }

            next.WritePoint = next.WriteStart;
            next.ReadPoint = next.ReadStart;
            next.AvailPoint = i32_n32(n32_i32(next.ReadPoint) - 1);
            match nodetype {
                "H.0.N" | "H.0.G" | "H.0.S" | "H.1.N" | "H.1.G" => {
                    next.AvailPoint = i32_n32(n32_i32(next.AvailPoint) + e.0 - l.1);
                }
                "H.1.S" => {
                    next.AvailPoint = i32_n32(n32_i32(next.AvailPoint) + e.0 + l.0);
                }
                "A.0.N" | "A.0.G" | "A.0.S" | "A.1.N" | "A.1.G" => {
                    next.AvailPoint = i32_n32(n32_i32(next.AvailPoint) - l.0 - l.1);
                }
                "A.1.S" | "NULL" => {}
                other => {
                    nodetype_error(status, other);
                    return;
                }
            }
        }
        status.pipeline.Index_in = (0, 0);
        status.pipeline.Index_out = (0, 0);
    }

    status.pipeline.minlimit = match nodetype {
        "H.0.N" | "H.0.G" | "H.0.S" | "H.1.N" | "H.1.G" | "A.0.N" | "A.0.G" | "A.0.S" | "A.1.N" | "A.1.G"
        | "NULL" => n32_i32(pipeprm.inputminlimit),
        "H.1.S" | "A.1.S" => n32_i32(pipeprm.inputminlimit) + lcurr.0 + lcurr.1,
        other => {
            nodetype_error(status, other);
            return;
        }
    };

    if pipeprm.kernellevel == 0 {
        status.pipeline.Index_in.0 = if let Some(next) = nextpool.as_deref() {
            n32_i32(next.WritePoint)
        } else {
            n32_i32(currpool.ReadPoint)
        };
    } else if pipeprm.kernellevel == 1 {
        status.pipeline.Index_in.0 = n32_i32(currpool.ReadPoint);
    }

    if let Some(next) = nextpool.as_deref() {
        let avail_number = n32_i32(next.AvailPoint) - n32_i32(next.ReadPoint) + 1;
        status.pipeline.Index_out.0 = match nodetype {
            "H.0.N" | "H.0.G" | "H.0.S" | "A.0.S" => {
                (n32_i32(next.WritePoint) - l.1).max(n32_i32(next.WritePoint) - l.1 - avail_number)
            }
            "H.1.N" | "H.1.G" => n32_i32(next.WritePoint).max(n32_i32(next.WritePoint) - avail_number),
            "H.1.S" | "A.1.N" | "A.1.G" | "A.1.S" => n32_i32(next.WritePoint),
            "A.0.N" | "A.0.G" => n32_i32(next.WritePoint) - l.1,
            "NULL" => 0,
            other => {
                nodetype_error(status, other);
                return;
            }
        };
        status.pipeline.Do2i = match nodetype {
            "H.0.N" | "H.0.G" | "H.1.N" | "H.1.G" | "H.0.S" | "A.0.S" => (-l.1).max(-l.1 - avail_number),
            "H.1.S" | "A.1.S" => l.0,
            "A.0.N" | "A.0.G" | "A.1.N" | "A.1.G" => -l.1,
            "NULL" => 0,
            other => {
                nodetype_error(status, other);
                return;
            }
        };
    }

    if nextpool.as_deref().map(|n| n.circulatemode).unwrap_or(true) {
        status.pipeline.Nexpand = 0;
    } else if let Some(next) = nextpool.as_deref() {
        status.pipeline.Nexpand = match nodetype {
            "H.0.N" | "H.0.G" => {
                l.0 * i32::from(n32_i32(next.WriteEnd) + e.1 > n32_i32(next.poolsize) - 1)
            }
            "H.1.N" | "H.1.G" => {
                (l.0 + l.1) * i32::from(n32_i32(next.WriteEnd) + l.1 + e.1 > n32_i32(next.poolsize) - 1)
            }
            "H.0.S" | "NULL" => 0,
            "H.1.S" => -l.0 - l.1,
            other => {
                nodetype_error(status, other);
                return;
            }
        };
    }

    if status.pipeline.isshotstart {
        match nodetype {
            "H.0.N" | "H.0.G" | "H.1.N" | "H.1.G" => {
                let e1 = if q.0 == 0 { 0 } else { (e.0 * q.1 + q.0 - 1) / q.0 };
                status.pipeline.minlimit = status.pipeline.minlimit.max(1 - e1);
            }
            "H.0.S" => {
                let e1 = if q.0 == 0 { 0 } else { (e.0 * q.1 + q.0 - 1) / q.0 };
                status.pipeline.minlimit = status.pipeline.minlimit.max(1 - e1 + lcurr.1);
            }
            "H.1.S" | "A.0.N" | "A.0.G" | "A.0.S" | "A.1.N" | "A.1.G" | "A.1.S" | "NULL" => {}
            other => {
                nodetype_error(status, other);
                return;
            }
        }
        if nodetype == "H.1.S" && nextpool.is_some() {
            status.pipeline.Index_out.0 = 0;
            status.pipeline.Do2i = -e.0;
        }
    }

    let ishotend1 = currpool.WritePoint == i32_n32(n32_i32(currpool.WriteEnd) + 1)
        || (currpool.WriteEnd.is_pos_infinity() && false);
    if ishotend1 {
        if nodetype == "H.0.S" && !currpool.circulatemode {
            status.pipeline.Nexpand = 0.max(e.1);
        } else if nodetype == "H.1.S" {
            status.pipeline.Nexpand = e.1 - l.0;
        }
        if nextpool.is_some()
            && ((currpool.circulatemode && !nextpool.as_deref().unwrap().circulatemode) || nodetype == "A.1.S")
        {
            currpool.AvailPoint = i32_n32(n32_i32(currpool.ReadEnd) + lcurr.0 + lcurr.1);
        }
    }
    if !ishotend1 {
        status.pipeline.Nexpand += nexp;
    }

    let curr_avail = n32_i32(currpool.AvailPoint) - n32_i32(currpool.ReadPoint) + 1;
    let check_number = n32_i32(pipeprm.inputmaxlimit).min(curr_avail);
    let (m, n) = checkreadingnum(
        nextpool.as_deref(),
        check_number,
        pipeprm.viewrescale,
        pipeprm.viewcommon,
        status.pipeline.Nexpand,
        ishotend1,
    );
    status.pipeline.Ninres = m;

    if n < status.pipeline.minlimit && !ishotend1 {
        status.pipeline.readnumber = 0;
        status.pipeline.writenumber = 0;
        status.pipeline.newAvail = 0;
        let viewcommon = n32_i32(pipeprm.viewcommon).max(1);
        let curr_avail_common = (curr_avail / viewcommon) * viewcommon;
        status.jobdone = if curr_avail_common < status.pipeline.minlimit { 3 } else { 6 };
        info!(
            "[{}] priostep jobdone={} curr_avail={} n={} minlimit={} ishotend1={} nextWriteStuck={} WP={} WE={} RP={} AP={}",
            status.nodename,
            status.jobdone,
            curr_avail,
            n,
            status.pipeline.minlimit,
            ishotend1,
            nextpool.as_deref().map(|p| p.WriteStuck).unwrap_or(false),
            nextpool.as_deref().map(|p| n32_i32(p.WritePoint)).unwrap_or(0),
            nextpool.as_deref().map(|p| n32_i32(p.WriteEnd)).unwrap_or(0),
            n32_i32(currpool.ReadPoint),
            n32_i32(currpool.AvailPoint)
        );
        return;
    }

    let mut w2we = 0;
    if let Some(next) = nextpool.as_deref() {
        w2we = n32_i32(next.WriteEnd) - n32_i32(next.WritePoint) + 1;
        match nodetype {
            "H.0.N" | "H.0.G" | "H.0.S" | "H.1.N" | "H.1.G" | "A.0.N" | "A.0.G" | "A.0.S" | "A.1.N" | "A.1.G" => {
                if w2we < m {
                    status.Err(-302, "outof writable range.");
                    return;
                }
            }
            "H.1.S" | "A.1.S" => {
                if w2we < m - l.0 - l.1 {
                    status.Err(-302, "outof writable range.");
                    return;
                }
            }
            "NULL" => {}
            other => {
                nodetype_error(status, other);
                return;
            }
        }
    }

    match nodetype {
        "H.0.N" | "H.0.G" | "H.0.S" | "H.1.N" | "H.1.G" | "A.0.N" | "A.0.G" | "A.0.S" | "A.1.N" | "A.1.G" => {
            status.pipeline.readnumber = n;
            status.pipeline.writenumber = m;
            status.pipeline.newAvail = m;
        }
        "H.1.S" | "A.1.S" => {
            status.pipeline.readnumber = n - lcurr.0 - lcurr.1;
            status.pipeline.writenumber = m - l.0 - l.1;
            status.pipeline.newAvail = m - l.0 - l.1;
        }
        "NULL" => {
            status.pipeline.readnumber = n;
            status.pipeline.writenumber = 0;
            status.pipeline.newAvail = 0;
        }
        other => {
            nodetype_error(status, other);
            return;
        }
    }

    status.pipeline.Index_in.1 = status.pipeline.Index_in.0 + n - 1;
    if let Some(next) = nextpool.as_deref() {
        status.pipeline.Index_out.1 = match nodetype {
            "H.0.N" | "H.0.G" => (n32_i32(next.WritePoint) + m + l.0 - 1).min(n32_i32(next.WriteEnd) + e.1),
            "H.1.N" | "H.1.G" => {
                (n32_i32(next.WritePoint) + m + l.0 + l.1 - 1).min(n32_i32(next.WriteEnd) + l.1 + e.1)
            }
            "H.0.S" | "A.0.S" => n32_i32(next.WritePoint) + m - l.1 - 1,
            "H.1.S" | "A.1.S" => n32_i32(next.WritePoint) + m - l.0 - l.1 - 1,
            "A.0.N" | "A.0.G" => n32_i32(next.WritePoint) + m + l.0 - 1,
            "A.1.N" | "A.1.G" => n32_i32(next.WritePoint) + m + l.0 + l.1 - 1,
            "NULL" => 0,
            other => {
                nodetype_error(status, other);
                return;
            }
        };
    }

    status.pipeline.isshotend = if nextpool.is_some() {
        (w2we == status.pipeline.writenumber) && ishotend1
    } else {
        currpool.WritePoint == currpool.WriteEnd
    };

    if nextpool.is_some() && status.pipeline.isshotend {
        match nodetype {
            "H.0.N" | "H.0.G" | "H.0.S" | "H.1.N" | "H.1.G" | "H.1.S" => {
                status.pipeline.newAvail += l.1 + e.1;
            }
            "A.0.N" | "A.0.G" | "A.0.S" | "A.1.N" | "A.1.G" => {
                status.pipeline.newAvail += l.0 + l.1;
            }
            "A.1.S" | "NULL" => {}
            other => {
                nodetype_error(status, other);
                return;
            }
        }
        if pipeprm.relystrategy == 2 {
            if let Some(next) = nextpool.as_deref() {
                status.pipeline.Index_out.1 = match nodetype {
                    "H.0.S" => n32_i32(next.WriteEnd) + e.1,
                    "H.1.S" => n32_i32(next.WriteEnd) + e.1 + l.1,
                    "A.0.S" => n32_i32(next.WriteEnd) + l.0,
                    "A.1.S" => n32_i32(next.WriteEnd),
                    "NULL" => 0,
                    other => {
                        nodetype_error(status, other);
                        return;
                    }
                };
            }
        }
        if nodetype == "H.1.S" || nodetype == "A.1.S" {
            status.pipeline.readnumber = n;
        }
        if n != curr_avail {
            status.pipeline.readnumber = curr_avail;
        }
    }

    if let Some(next) = nextpool.as_deref() {
        if status.pipeline.newAvail > 0 {
            status.pipeline.Index_avail = (
                (n32_i32(next.AvailPoint) + 1).max(0),
                (n32_i32(next.AvailPoint) + status.pipeline.newAvail).max(0),
            );
        } else {
            status.pipeline.Index_avail = (n32_i32(next.AvailPoint) + 1, n32_i32(next.AvailPoint));
        }
    }

    if status.pipeline.readnumber == curr_avail {
        status.jobdone = 1;
        if let Some(next) = nextpool.as_deref() {
            if n32_i32(next.AvailPoint) + status.pipeline.newAvail < n32_i32(next.ReadPoint) {
                status.jobdone = 4;
            }
        }
    } else {
        status.jobdone = 2;
        if let Some(next) = nextpool.as_deref() {
            if n32_i32(next.AvailPoint) + status.pipeline.newAvail < n32_i32(next.ReadPoint) {
                status.jobdone = 7;
            }
        }
    }
}

fn checkreadingnum(
    nextpool: Option<&PipePool>,
    availnum: i32,
    viewrescale: (i32, i32),
    viewcommon: n32,
    viewexpand: i32,
    isshotend: bool,
) -> (i32, i32) {
    let mut viewrescale = viewrescale;
    if viewrescale.1 == 0 {
        viewrescale.1 = 1;
    }
    let qc = if viewcommon.is_nan() {
        viewrescale.1
    } else {
        n32_i32(viewcommon).max(1)
    };
    let availnum = availnum.max(0);

    if nextpool.map(|p| p.circulatemode).unwrap_or(true) || viewrescale.0 == 0 {
        if !isshotend {
            let n = (availnum / qc) * qc;
            let m = n * viewrescale.0 / viewrescale.1;
            (m, n)
        } else {
            let n = availnum;
            let m = availnum * viewrescale.0 / viewrescale.1;
            (m, n)
        }
    } else if nextpool.map(|p| p.WriteStuck).unwrap_or(false) {
        (0, 0)
    } else {
        let next = nextpool.unwrap();
        let d = n32_i32(next.poolsize) - n32_i32(next.WritePoint) - viewexpand;
        if !isshotend {
            let m1 = (availnum / qc) * qc * viewrescale.0 / viewrescale.1;
            let m2 = if viewrescale.0 == 0 { 0 } else { (d / viewrescale.0) * viewrescale.0 };
            let m = m1.min(m2).max(0);
            let n = m * viewrescale.1 / viewrescale.0.max(1);
            (m, n)
        } else {
            let m3 = availnum * viewrescale.0 / viewrescale.1;
            if m3 < d {
                (m3, availnum)
            } else {
                let m1 = (availnum / qc) * qc * viewrescale.0 / viewrescale.1;
                let m2 = if viewrescale.0 == 0 { 0 } else { (d / viewrescale.0) * viewrescale.0 };
                let m = m1.min(m2).max(0);
                let n = m * viewrescale.1 / viewrescale.0.max(1);
                (m, n)
            }
        }
    }
}

fn nodetype_error(status: &mut CurrentStatus, nodetype: &str) {
    status.Err(-309, format!("illeagal nodetype {}.", nodetype));
}

fn pool_slot(index: i32, poolsize: i32, circulate: bool) -> Option<usize> {
    if poolsize <= 0 {
        return None;
    }
    let slot = if circulate {
        index.rem_euclid(poolsize)
    } else {
        index
    };
    if slot < 0 || slot >= poolsize {
        None
    } else {
        Some(slot as usize)
    }
}

fn pooldatacopy(
    currpool: &PipePool,
    nextpool: &PipePool,
    carrypool: &mut PipePool,
    writenum: i32,
    method: &str,
) -> i32 {
    let mut read_point = n32_i32(currpool.ReadPoint);
    let mut write_point = n32_i32(nextpool.WritePoint);
    let mut n = writenum;
    clamp_copy_range(currpool, nextpool, &mut read_point, &mut write_point, &mut n);
    clamp_copy_range(currpool, nextpool, &mut read_point, &mut write_point, &mut n);
    if n <= 0 {
        return 0;
    }

    let curr_size = n32_i32(currpool.poolsize);
    let carry_size = n32_i32(carrypool.poolsize);
    let curr_circ = currpool.circulatemode;
    let carry_circ = carrypool.circulatemode;
    let datasize = carrypool.datasize.max(currpool.datasize);
    let basis = carrypool.databasis.max(1);
    let viewbytes = currpool.datasize.max(1);

    match (&currpool.data, &mut carrypool.data) {
        (PoolData::Raw(src), PoolData::Raw(dst)) => {
            copy_raw(
                src,
                dst,
                curr_size,
                carry_size,
                curr_circ,
                carry_circ,
                datasize,
                basis,
                read_point,
                write_point,
                n,
                method,
            );
            n
        }
        (PoolData::InputBuffer(src), PoolData::InputBuffer(dst)) => {
            copy_bytes(
                src.data.as_slice(),
                &mut dst.data,
                curr_size,
                carry_size,
                curr_circ,
                carry_circ,
                viewbytes,
                read_point,
                write_point,
                n,
            );
            n
        }
        _ => {
            error!("[pooldatacopy] pool data types do not match");
            0
        }
    }
}

fn clamp_copy_range(
    currpool: &PipePool,
    nextpool: &PipePool,
    read_point: &mut i32,
    write_point: &mut i32,
    writenum: &mut i32,
) {
    let curr_size = n32_i32(currpool.poolsize);
    let next_size = n32_i32(nextpool.poolsize);
    if currpool.circulatemode {
        *read_point = read_point.rem_euclid(curr_size.max(1));
    } else {
        if *read_point < 0 {
            *writenum -= -*read_point;
            *write_point += -*read_point;
            *read_point = 0;
        }
        if *read_point + *writenum > curr_size {
            *writenum = curr_size - *read_point;
        }
    }
    if nextpool.circulatemode {
        *write_point = write_point.rem_euclid(next_size.max(1));
    } else {
        if *write_point < 0 {
            *writenum -= -*write_point;
            *read_point += -*write_point;
            *write_point = 0;
        }
        if *write_point + *writenum > next_size {
            *writenum = next_size - *write_point;
        }
    }
}

fn copy_raw(
    src: &RawData,
    dst: &mut RawData,
    curr_size: i32,
    carry_size: i32,
    curr_circ: bool,
    carry_circ: bool,
    datasize: usize,
    basis: usize,
    read_point: i32,
    write_point: i32,
    n: i32,
    method: &str,
) {
    let view_len = datasize.saturating_mul(basis);
    if dst.rawhead.len() < carry_size.max(0) as usize {
        dst.rawhead.resize(carry_size.max(0) as usize, RawHead::default());
    }
    if dst.rawdata.len() < (carry_size.max(0) as usize).saturating_mul(view_len) {
        dst.rawdata
            .resize((carry_size.max(0) as usize).saturating_mul(view_len), 0.0);
    }
    for i in 0..n {
        let Some(si) = pool_slot(read_point + i, curr_size, curr_circ) else {
            continue;
        };
        let Some(di) = pool_slot(write_point + i, carry_size, carry_circ) else {
            continue;
        };
        if si < src.rawhead.len() && di < dst.rawhead.len() {
            dst.rawhead[di] = src.rawhead[si].clone();
        }
        if view_len == 0 {
            continue;
        }
        let s0 = si.saturating_mul(view_len);
        let d0 = di.saturating_mul(view_len);
        if s0 + view_len <= src.rawdata.len() && d0 + view_len <= dst.rawdata.len() {
            if method.eq_ignore_ascii_case("cum") {
                for k in 0..view_len {
                    dst.rawdata[d0 + k] += src.rawdata[s0 + k];
                }
            } else if method.eq_ignore_ascii_case("clear") {
                for k in 0..view_len {
                    dst.rawdata[d0 + k] = 0.0;
                }
            } else {
                dst.rawdata[d0..d0 + view_len].copy_from_slice(&src.rawdata[s0..s0 + view_len]);
            }
        }
    }
}

fn copy_bytes(
    src: &[u8],
    dst: &mut [u8],
    curr_size: i32,
    carry_size: i32,
    curr_circ: bool,
    carry_circ: bool,
    view: usize,
    read_point: i32,
    write_point: i32,
    n: i32,
) {
    for i in 0..n {
        let Some(si) = pool_slot(read_point + i, curr_size, curr_circ) else {
            continue;
        };
        let Some(di) = pool_slot(write_point + i, carry_size, carry_circ) else {
            continue;
        };
        let s0 = si.saturating_mul(view);
        let d0 = di.saturating_mul(view);
        if s0 + view <= src.len() && d0 + view <= dst.len() {
            dst[d0..d0 + view].copy_from_slice(&src[s0..s0 + view]);
        }
    }
}

pub(crate) fn run_donothing_node(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    nodepriostep(dataflow, prmflow, status);
    if !status.topass {
        nodepoststep(dataflow, prmflow, status);
    }
    // concurrency probe: hold the worker while jobrunning is still true
    let sleep_ms = rand::rng().random_range(10u64..=80);
    info!(
        "[{}] donothing sleep {}ms thread={:?}",
        status.nodename,
        sleep_ms,
        thread::current().id()
    );
    thread::sleep(Duration::from_millis(sleep_ms));
    status.jobrunning = false;
}

fn sub_point(point: n32, n: i32) -> n32 {
    if point.is_finite() {
        i32_n32(n32_i32(point) - n)
    } else {
        point
    }
}

fn shift_pool_points(pool: &mut PipePool, removenumber: i32) {
    if removenumber <= 0 {
        return;
    }
    pool.ReadPoint = sub_point(pool.ReadPoint, removenumber);
    pool.ReadStart = sub_point(pool.ReadStart, removenumber);
    pool.ReadEnd = sub_point(pool.ReadEnd, removenumber);
    pool.WritePoint = sub_point(pool.WritePoint, removenumber);
    pool.WriteStart = sub_point(pool.WriteStart, removenumber);
    pool.WriteEnd = sub_point(pool.WriteEnd, removenumber);
    pool.AvailPoint = sub_point(pool.AvailPoint, removenumber);
}

fn shift_pool_data(pool: &mut PipePool, removenumber: i32) {
    if removenumber <= 0 {
        return;
    }
    let poolsize = n32_i32(pool.poolsize).max(0) as usize;
    let remove = removenumber as usize;
    let datasize = pool.datasize.max(1);
    let basis = pool.databasis.max(1);
    match &mut pool.data {
        PoolData::Raw(raw) => {
            if remove >= raw.rawhead.len() {
                raw.rawhead.fill(RawHead::default());
            } else {
                raw.rawhead.drain(0..remove);
                raw.rawhead.resize(poolsize.max(raw.rawhead.len()), RawHead::default());
            }
            let view = datasize.saturating_mul(basis);
            let drop = remove.saturating_mul(view);
            if drop >= raw.rawdata.len() {
                raw.rawdata.fill(0.0);
            } else {
                raw.rawdata.drain(0..drop);
                raw.rawdata.resize(poolsize.saturating_mul(view), 0.0);
            }
        }
        PoolData::InputBuffer(buf) => {
            let drop = remove.saturating_mul(datasize);
            if drop >= buf.data.len() {
                buf.data.fill(0);
            } else {
                buf.data.drain(0..drop);
                buf.data.resize(poolsize.saturating_mul(datasize), 0);
            }
        }
        _ => {}
    }
}

fn poolrecycle(pool: &mut PipePool, forced_remove: Option<i32>, shift_data: bool) -> i32 {
    let mut removenumber = if pool.circulatemode {
        0
    } else {
        match pool.recylestrategy {
            0 => 0,
            1 | 2 => {
                let do_it = pool.recylestrategy == 1
                    || n32_i32(pool.WritePoint) >= n32_i32(pool.warningstage);
                if do_it {
                    forced_remove.unwrap_or_else(|| {
                        let keepbottom = n32_i32(pool.keepbottom).max(0);
                        (n32_i32(pool.ReadPoint) - keepbottom).max(0)
                    })
                } else {
                    0
                }
            }
            _ => 0,
        }
    };
    if removenumber > 0 {
        if shift_data {
            shift_pool_data(pool, removenumber);
        }
        shift_pool_points(pool, removenumber);
    }

    let avail_number = n32_i32(pool.AvailPoint) - n32_i32(pool.ReadPoint) + 1;
    if pool.WriteStuck && avail_number == 0 {
        pool.WriteStuck = false;
        if pool.circulatemode {
            let poolsize = n32_i32(pool.poolsize).max(1);
            let orig_read = n32_i32(pool.ReadPoint);
            let new_read = (orig_read - 1).rem_euclid(poolsize);
            pool.ReadPoint = i32_n32(new_read);
            pool.WritePoint = i32_n32(n32_i32(pool.WritePoint) + new_read - orig_read);
            removenumber = poolsize;
        }
        if pool.ReadEnd.is_finite() {
            pool.ReadEnd = n32::INFINITY;
        }
        pool.ReadStart = pool.ReadPoint;
        if pool.WriteEnd.is_finite() && !pool.circulatemode {
            pool.WriteEnd = n32::INFINITY;
        }
        pool.WriteStart = pool.WritePoint;
        if shift_data {
            shift_pool_data(pool, n32_i32(pool.poolsize).max(0));
        }
        pool.AvailPoint = i32_n32(n32_i32(pool.ReadPoint) - 1);
        pool.isshotstart = true;
        pool.recycled = true;
    }
    removenumber
}

pub(crate) fn owner_input_keys(dataflow: &Dataflow, nodename: &str) -> Vec<(String, String)> {
    let mut keys: Vec<_> = dataflow
        .pipepool
        .keys()
        .filter(|(_, read)| read == nodename)
        .cloned()
        .collect();
    keys.sort();
    keys.into_iter()
        .filter(|key| {
            let Some(arc) = pool_arc(dataflow, key) else {
                return false;
            };
            match arc.lock() {
                Ok(pool) => !pool.iscarried,
                Err(_) => false,
            }
        })
        .collect()
}

pub(crate) fn bound_set_writers(dataflow: &Dataflow, key: &(String, String)) -> Vec<String> {
    let mut writers = vec![key.0.clone()];
    let Some(arc) = pool_arc(dataflow, key) else {
        return writers;
    };
    let pool = arc.lock().unwrap();
    for carry in &pool.carriages {
        if !carry.0.is_empty() && !writers.iter().any(|w| w == &carry.0) {
            writers.push(carry.0.clone());
        }
    }
    writers
}

pub(crate) fn recycle_bound_set(dataflow: &Dataflow, key: &(String, String)) {
    let Some(owner_arc) = pool_arc(dataflow, key) else {
        return;
    };
    let (removenumber, carriages) = {
        let mut owner = owner_arc.lock().unwrap();
        if owner.iscarried {
            return;
        }
        let removenumber = poolrecycle(&mut owner, None, true);
        (removenumber, owner.carriages.clone())
    };
    for carry in carriages {
        let carry_key = (carry.0.clone(), carry.1.clone());
        let Some(pools) = dataflow.pipepool.get(&carry_key) else {
            continue;
        };
        let Some(arc) = pools.get(carry.2).cloned().or_else(|| pools.first().cloned()) else {
            continue;
        };
        let mut pool = arc.lock().unwrap();
        poolrecycle(&mut pool, Some(removenumber), false);
    }
}

pub(crate) fn recycle_node_pool(dataflow: &Dataflow, status: &Status) {
    for key in owner_input_keys(dataflow, &status.nodename) {
        recycle_bound_set(dataflow, &key);
    }
}

pub(crate) fn print_pool_points(dataflow: &Dataflow) {
    let mut keys: Vec<_> = dataflow.pipepool.keys().cloned().collect();
    keys.sort();
    for key in keys {
        if let Some(pool) = dataflow.pipepool.get(&key).and_then(|v| v.first()) {
            let pool = pool.lock().unwrap();
            println!(
                "pipepool[({}, {})] ReadPoint={} WritePoint={} AvailPoint={} poolsize={}",
                key.0,
                key.1,
                n32_i32(pool.ReadPoint),
                n32_i32(pool.WritePoint),
                n32_i32(pool.AvailPoint),
                n32_i32(pool.poolsize)
            );
            if let PoolData::Raw(raw) = &pool.data {
                if let Some(head) = raw.rawhead.first() {
                    let sample = raw.rawdata.first().copied().unwrap_or(0.0);
                    println!(
                        "  rawhead[0] ReadingNumber={} ShotNumber={} KV={} mA={} rawdata[0]={}",
                        head.ReadingNumber, head.ShotNumber, head.KV, head.mA, sample
                    );
                }
            }
        }
    }
}
