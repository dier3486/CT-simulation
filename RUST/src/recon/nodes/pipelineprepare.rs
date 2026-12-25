use log::{info, error};
use std::sync::{Arc, Mutex};
use num::integer::lcm;
use crate::recon::{n32, CarryPool, Dataflow, Prmflow, Status, PipePool, PoolData};
// use super::NodePrmPipeline;

pub fn pipelineprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) {
    // info
    info!("[pipelineprepare] hit");

    // back up the status.nodename
    let originalnodename = status.nodename.clone();

    // loop the nodes
    for node in status.pipeline.nodes.clone().iter() {
        // reset the status.nodename
        status.nodename = node.nodename.clone();
        // call the prepare function of the node
        if !node.prepare(dataflow, prmflow, status) {
            if status.jobdone == 0 {
                status.nodename = originalnodename;
                return;
            }
            else {
                error!("[pipelineprepare] node [{}] failed in prepare: code{}, {}", 
                    node.nodename, status.errorcode, status.errormessage);
                info!("[pipelineprepare] but continue");
            }
        }
        // while a node is not registered in StatusNode.prepare it will return true and skip the node function prepare.

        // call default prepare function 
        if !defaultprepare(dataflow, prmflow, status) {
            status.nodename = originalnodename;
            return;
        }
    }

    // auto set carry nodes, only for pipepool(1) no branches
    let mut nodename = status.pipeline.last_node();
    while nodename != "NULL" {
        let prevnode = status.pipeline.get_prev_nodename(&nodename);
        if prevnode == "NULL" {
            break;
        }

        // if Some(dataflow.prevpool_guard) and Some(dataflow.nextpool_guard)
        if let (Some(mut prevpool), Some(mut currpool)) = 
        (dataflow.prevpool_guard(&prevnode, &status.pipeline, 0), 
         dataflow.prevpool_guard(&nodename, &status.pipeline, 0)) {
            let pipeprm = prmflow.pipe.nodes.get_mut(&nodename);
            if let Some(pipeprm) = pipeprm {
                let pipeprm = pipeprm.pipelineprm_asmut().unwrap();
                if !prevpool.iscarried && pipeprm.iscarried {
                    pipeprm.iscarried = false;
                }
            }
            // is the previous node carried?
            let is_prevcarried = prmflow.pipe.nodes.get_mut(&prevnode)
                .and_then(|node| node.pipelineprm_asmut())
                .map(|p| p.iscarried)
                .unwrap_or(false);
            if is_prevcarried {
                prevpool.iscarried = true;
                // let prmflow.pipe.nodes.(prevnode).pipelineprm().currcirculte = 
                //     prmflow.pipe.nodes.(noadename).pipelineprm().currcirculte.
                let currcirculte = prmflow.pipe.nodes.get_mut(&nodename)
                    .and_then(|node| node.pipelineprm_asmut())
                    .and_then(|p| p.currcirculte);
                if let Some(prevpipeprm) = prmflow.pipe.nodes.get_mut(&prevnode)
                    .and_then(|node| node.pipelineprm_asmut())
                {
                    prevpipeprm.currcirculte = currcirculte;
                }
                // if (prmflow.pipe.(prevnode).pipeline.inputminlimit < prmflow.pipe.(nodename).pipeline.inputminlimit)
                // then prmflow.pipe.(prevnode).pipeline.inputminlimit = prmflow.pipe.(nodename).pipeline.inputminlimit;
                let inputminlimit = prmflow.pipe.nodes.get_mut(&nodename)
                    .and_then(|node| node.pipelineprm_asmut())
                    .map(|p| p.inputminlimit);
                if let (Some(prevpipeprm), Some(inputminlimit)) = (
                    prmflow.pipe.nodes.get_mut(&prevnode).and_then(|node| node.pipelineprm_asmut()),
                    inputminlimit,
                ) {
                    if prevpipeprm.inputminlimit < inputminlimit {
                        prevpipeprm.inputminlimit = inputminlimit;
                    }
                }
                // let prevpool.circulatemode = nextpool.circulatemode;
                prevpool.circulatemode = currpool.circulatemode;
                // let setpoolsize = max(prevpool.poolsize, nextpool.poolsize); (I know they are n32)
                let maxpoolsize = if prevpool.poolsize > currpool.poolsize {
                    prevpool.poolsize
                } else {
                    currpool.poolsize
                };
                prevpool.poolsize = maxpoolsize;    
                // skip to check the 'objecttype'
                // carry pool
                let is_currcarried = prmflow.pipe.nodes.get_mut(&nodename)
                    .and_then(|node| node.pipelineprm_asmut())
                    .map(|p| p.iscarried)
                    .unwrap_or(false);
                if is_currcarried {
                    prevpool.carrynode_matlab = currpool.carrynode_matlab.clone(); // I know it is not used
                    prevpool.carrypool = currpool.carrypool.clone();
                    // nextpool.carriages.push(CarryPool(nodename.clone(), prevnode.clone(), 0));
                    // not now, I will push them later
                } else {
                    prevpool.carrynode_matlab = nodename.clone(); // I know it is not used
                    prevpool.carrypool = CarryPool(prevnode.clone(), nodename.clone(), 0);
                }
            }
        }
        nodename = prevnode;
    }

    // loop the dataflow.pipepool to clean the carries
    let poolkeys: Vec<(String, String)> = dataflow.pipepool.keys().cloned().collect();
    for (prevnode, nodename) in poolkeys {
        // loop the dataflow.pipepool[prevnode, nodename]
        let pools = dataflow.pipepool.get(&(prevnode.clone(), nodename.clone())).unwrap().clone();
        for (idx, pipepool) in pools.iter().enumerate() {
            let (iscarried, carry) = {
                let pipepool = pipepool.lock().unwrap();
                (pipepool.iscarried, pipepool.carrypool.clone())
            };
            if iscarried {
                let carrypool = dataflow.carryrecurse(carry);
                pipepool.lock().unwrap().carrypool = carrypool.clone();
                // and fix the carrynode_matlab
                pipepool.lock().unwrap().carrynode_matlab = carrypool.1.clone();
                // push the carrypool to the owner's carriages
                let thispool = CarryPool(prevnode.clone(), nodename.clone(), idx);
                let mut owner = dataflow.pipepool
                    .get(&(carrypool.0.clone(), carrypool.1.clone()))
                    .unwrap()[carrypool.2]
                    .lock()
                    .unwrap();
                if !owner.carriages.contains(&thispool) {
                    owner.carriages.push(thispool);
                }
            }
        }
    }

    // loop the nodes in prmflow.pipe.nodes to check the poolsize
    for (nodename, node) in prmflow.pipe.nodes.iter() {
        let Some(nodeprm) = node.pipelineprm() else {
            continue;
        };
        // objecttype = prmflow.pipe.(nodename).pipeline.objecttype;
        let objecttype = nodeprm.objecttype.clone();
        if let Some(mut prevpool) = 
        dataflow.prevpool_guard(&nodename, &status.pipeline, 0){
            // set default poolsize while it is -1
            match objecttype.as_str() {
                "rawdata" => {
                    if prevpool.poolsize == n32::new(-1) {
                        prevpool.poolsize = n32::new(prmflow.system.defaultrawpoolsize as i32);
                    }
                    if prevpool.datasize == 0 {
                        if let Some(detector) = prmflow.system.detector.as_object() {
                            let npixel = detector.get("Npixel").and_then(|v| v.as_u64()).unwrap_or(0) as usize;
                            let nslice = detector
                                .get("Nmergedslice")
                                .or_else(|| detector.get("Nslice"))
                                .and_then(|v| v.as_u64())
                                .unwrap_or(0) as usize;
                            if npixel > 0 && nslice > 0 {
                                prevpool.datasize = npixel.saturating_mul(nslice);
                            }
                        }
                    }
                    if matches!(prevpool.data, PoolData::None) {
                        prevpool.data = PoolData::newraw();
                    }
                }
                "inputbuffer" => {
                    if prevpool.poolsize == n32::new(-1) {
                        prevpool.poolsize = n32::new(prmflow.system.defaultrawpoolsize as i32);
                    }
                    if prmflow.protocol.rawdatasize > 0 {
                        prevpool.datasize = prmflow.protocol.rawdatasize;
                    }
                    if matches!(prevpool.data, PoolData::None) {
                        prevpool.data = PoolData::newinputbuffer();
                    }
                }
                "image" => {
                    if prevpool.poolsize == n32::new(-1) {
                        prevpool.poolsize = n32::new(prmflow.system.defaultimagepoolsize as i32);
                    }
                    if matches!(prevpool.data, PoolData::None) {
                        prevpool.data = PoolData::newimage();
                    }
                }
                _ => {
                    error!("[pipelineprepare] objecttype [{}] is not supported", objecttype);
                },
            }
        }
    }

    // loop the dataflow.pipepools to set the bufferresource depending on the node 0
    for ((_prevnode, nodename), pools) 
        in dataflow.pipepool.iter() {
        // let currresource = prmflow.pipe.nodes.get(prevnode.as_str()).unwrap()
        //     .pipelineprm().unwrap().currresource.clone();
        let Some(nodeprm) = 
            prmflow.pipe.nodes.get(nodename.as_str())
            .and_then(|node| node.pipelineprm()) else {
                continue;
        };
        let currresource = nodeprm.currresource.clone();
        if nodeprm.currresource == 0 {
            for pipepool in pools.iter() {
                let mut pipepool = pipepool.lock().unwrap();
                pipepool.bufferresource = "CPU".to_string();
            }
        }
        else {
            for pipepool in pools.iter() {
                let mut pipepool = pipepool.lock().unwrap();
                pipepool.bufferresource = format!("GPU device{}", currresource);
            }
        }
    }

    
    // nodetype from circulate mode, kernel level, and rely strategy
    let nodenames: Vec<(String, String)> = status
        .pipeline
        .pipelinehash
        .iter()
        .map(|(name, index)| (name.clone(), status.pipeline.nodes[*index].nextnode.clone()))
        .collect();
    for (nodename, nextnode) in nodenames {
        let nodetype = if nextnode == "NULL" {
            "NULL".to_string()
        } else {
            let curr_circ = dataflow
                .prevpool_guard(&nodename, &status.pipeline, 0)
                .map(|pool| pool.circulatemode)
                .unwrap_or(false);
            let next_circ = dataflow
                .prevpool_guard(&nextnode, &status.pipeline, 0)
                .map(|pool| pool.circulatemode)
                .unwrap_or(false);
            let pipeprm = prmflow.pipe.nodes.get(&nodename).and_then(|n| n.pipelineprm());
            let kernellevel = pipeprm.map(|p| p.kernellevel).unwrap_or(0).clamp(0, 1);
            let relystrategy = pipeprm.map(|p| p.relystrategy).unwrap_or(0).min(2);
            format!(
                "{}-{}.{}.{}",
                if curr_circ { "A" } else { "H" },
                if next_circ { "A" } else { "H" },
                kernellevel,
                ["N", "G", "S"][relystrategy as usize]
            ).to_string()
        };
        if let Some(pipeprm) = prmflow
            .pipe
            .nodes
            .get_mut(&nodename)
            .and_then(|n| n.pipelineprm_asmut())
        {
            pipeprm.nodetype = nodetype;
        }
    }

    // initial the pool and branches
    // then push the traces
    // loop the dataflow.pipepools
    for pools in dataflow.pipepool.values() {

        // each key is (prevnode, nodename); the vec covers pool[0] and any branch pools
        for pipepool in pools.iter() {
            let mut pool = pipepool.lock().unwrap();
            pool.initial();
            // then push the traces (a snapshot of the pool after initial, without nested traces
            // and without cloning pool.data — leave it as None)
            let data = std::mem::replace(&mut pool.data, PoolData::None);
            let mut snap = pool.clone();
            pool.data = data;
            snap.trace.clear();
            pool.trace.push(snap);
        }
    }
    
    // later

    status.nodename = originalnodename;
    status.jobdone = 1;

}


pub fn defaultprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {

    let nodename = status.nodename.clone();
    let prevnode = status.pipeline.get_prev_nodename(&nodename);
    let prevask = if prevnode != "NULL" {
        prmflow.pipe.nodes.get_mut(&prevnode).unwrap().pipelineprm_asmut().cloned()
    } else {
        None
    };
    
    let Some(nodeprm) = prmflow.pipe.nodes.get_mut(&nodename) else {
        error!("[defaultprepare] node [{}] not found in prmflow.pipe.nodes", nodename);
        return false;
    };

    let Some(pipeprm) = nodeprm.pipelineprm_asmut() else {
        // A node can reject the defaultprepare by not registering in StatusNode.pipelineprm.
        info!("[defaultprepare] node [{}] was skipped", nodename);
        return true;
    };

    // if any pipeprm.viewrely > 0, set pipeprm.relystrategy = 1
    if pipeprm.relystrategy == 0 && (pipeprm.viewrely.0 > 0 || pipeprm.viewrely.1 > 0) {
        pipeprm.relystrategy = 1;
    }

    if pipeprm.viewcommon.is_nan() {
        // the Least common multiple of viewrescale.1 and viewcommonfactor
        pipeprm.viewcommon = n32::new(lcm(pipeprm.viewrescale.1, pipeprm.viewcommonfactor.get().unwrap()));
    }

    // recover viewrely
    let viewrescale = pipeprm.viewrescale.clone();
    if viewrescale.1 == 0 {
        error!("[defaultprepare] viewrescale.1 is 0");
        return false;
    }
    if viewrescale.0 != 1 || viewrescale.1 != 1 {
        if pipeprm.viewrely.0 > 0 {
            pipeprm.viewrely.0 = (pipeprm.viewrely.0 - 1) / viewrescale.1 + 1;
        }
        if pipeprm.viewrely.1 > 0 {
            pipeprm.viewrely.1 = (pipeprm.viewrely.1 - 1) / viewrescale.1 + 1;
        }
        pipeprm.viewrely_out.0 = pipeprm.viewrely.0 * viewrescale.0 / viewrescale.1;
        pipeprm.viewrely_out.1 = pipeprm.viewrely.1 * viewrescale.0 / viewrescale.1;
    }
    else {
        pipeprm.viewrely_out = (pipeprm.viewrely.0, pipeprm.viewrely.1);

    }

    // viewdelay is the views to be delayed by current node
    pipeprm.viewdelay += pipeprm.viewrely.1;

    // output method
    if pipeprm.outputmethod == "NULL" {
        if pipeprm.relystrategy == 1 {
            pipeprm.outputmethod = "cum".to_string();
        }
        else {
            pipeprm.outputmethod = "overwrite".to_string();
        }
    }

    // circulate mode by view-rely stragety
    let mut currcircshall = false;
    let mut nextcircshall = false;
    if prmflow.protocol.scan == "Axial" {
        if pipeprm.viewdelay > 0 {
            currcircshall = true;
        }
        if pipeprm.viewrely.0 > 0 || pipeprm.viewrely.1 > 0 {
            match pipeprm.relystrategy {
                // greedy, next pool shall be circulate
                1 => nextcircshall = true,
                // stingy, current pool shall be circulate
                2 => currcircshall = true,
                _ => {},
            }
        }
    }
    // default currcirculte
    if pipeprm.currcirculte.is_none() {
        pipeprm.currcirculte = Some(currcircshall);
    }
    // default nextcirculte
    if pipeprm.nextcirculte.is_none() {
        pipeprm.nextcirculte = Some(nextcircshall);
    }

    // to check the askings by previous node
    // if asking ..
    if let Some(prevask) = prevask.as_ref() {
        // circulte asking — do not copy first-node input circulate onto later pools
        if let Some(prev_currcirculte) = prevask.currcirculte {
            let prevprev = status.pipeline.get_prev_nodename(&prevnode);
            if prevprev != "NULL" {
                pipeprm.currcirculte = Some(pipeprm.currcirculte.unwrap() | prev_currcirculte);
            }
        }
        // else just keep the initial value

        // viewdelayed
        pipeprm.viewdelayed = (prevask.viewdelayed + prevask.viewdelay) * prevask.viewrescale.0 / prevask.viewrescale.1;

        // datasize
        if !prevask.nextdatasize.is_nan() {
            pipeprm.currdatasize = prevask.nextdatasize.clone();
        }
        else if pipeprm.currdatasize.is_nan() {
            pipeprm.currdatasize = prevask.currdatasize.clone();
        }

        // gpuDevice asking
        pipeprm.currgpudevice = prevask.nextgpudevice.clone();

        // Resource asking
        if prevask.nextresource > 0 {
            pipeprm.currresource = prevask.nextresource.clone();
        }

        // poolsize asking
        if !pipeprm.currpoolsize.is_finite() {
            if prevask.nextpoolsize.is_finite() {
                pipeprm.currpoolsize = prevask.nextpoolsize.clone();
            }
            else {
                // TODO: shall be viewpershot for axial!
                pipeprm.currpoolsize = n32::new(-1);
            }
        }
        // keepbottom asking
        if !pipeprm.currkeepbottom.is_finite() {
            if prevask.nextkeepbottom.is_finite() {
                pipeprm.currkeepbottom = prevask.nextkeepbottom.clone();
            }
            else {
                pipeprm.currkeepbottom = n32::ZERO;
            }
        }
        // basis asking
        if prevask.nextdatabasis != 0 {
            pipeprm.currdatabasis = prevask.nextdatabasis.clone();
        }
        
        // resource asking
        if prevask.nextresource != 0 {
            pipeprm.currresource = prevask.nextresource.clone();
        }
    }
    else {
        // no viewdelayed
        pipeprm.viewdelayed = 0;

        // poolsize
        if !pipeprm.currpoolsize.is_finite() {
            // TODO: shall be viewpershot for axial!
            pipeprm.currpoolsize = n32::new(-1);
        }
        // keepbottom
        if !pipeprm.currkeepbottom.is_finite() {
            pipeprm.currkeepbottom = n32::ZERO;
        }
        // // basis
        // if pipeprm.currdatabasis == 0 {
        //     pipeprm.currdatabasis = 1;
        // }
    }

    // basis asks to next node
    if pipeprm.nextdatabasis == 0 {
        pipeprm.nextdatabasis = pipeprm.currdatabasis.clone();
    }
    // resource asks to next node
    if pipeprm.nextresource == 0 {
        pipeprm.nextresource = pipeprm.currresource.clone();
    }

    let prevnodepool = 
        if prevnode!="NULL" {
            dataflow.pipepool.entry((prevnode.clone(), nodename.clone()))
                 .or_insert(Vec::new())
        } else {
            // for the first node, whose previous node is "NULL"
            // push a new pipepool to the dataflow.pipepool(nodename, nodename)
            dataflow.pipepool.entry((nodename.clone(), nodename.clone()))
                 .or_insert(Vec::new())
        };
    // if prevnodepool is empty, push a new pipepool to the dataflow.pipepool(prevnode, nodename)
    if prevnodepool.is_empty() {
        prevnodepool.push(Arc::new(Mutex::new(PipePool::new())));
    }
    // let the prevnodepool be prevnodepool[0]
    let mut prevnodepool = prevnodepool[0].lock().unwrap();
    // don't like matlab code, here the user can not set PipePool's values in the configure file (no so called 'public' keys)
    
    // objecttype
    let objecttype = if pipeprm.objecttype != "NULL" {
        pipeprm.objecttype.clone().to_lowercase()
    } else if let Some(prevask) = prevask.as_ref() {
        if prevask.nextobjecttype != "NULL" {
            prevask.nextobjecttype.to_lowercase()
        } else {
            prevask.objecttype.to_lowercase()
        }
    } else {
        "rawdata".to_string()
    };
    pipeprm.objecttype = objecttype;

    // pool data type
    match pipeprm.objecttype.as_str() {
        "rawdata" => {
            // set the dataflow.pipepool(prevnode, nodename)[0].data to the PoolData:Raw
            prevnodepool.data = PoolData::newraw();
        }
        "inputbuffer" => {
            // first-node pool (nodename, nodename): packed file bytes, no head
            prevnodepool.data = PoolData::newinputbuffer();
            if prmflow.protocol.rawdatasize > 0 {
                prevnodepool.datasize = prmflow.protocol.rawdatasize;
            }
        }
        "image" => {
            prevnodepool.data = PoolData::newimage();
        }
        _ => {},
    }
    // pool circulatemode
    if pipeprm.currcirculte.is_some() {
        prevnodepool.circulatemode = pipeprm.currcirculte.unwrap();
    }
    // first-node input PipePool(nodename, nodename): never recycle, ends stay Inf
    if prevnode == "NULL" {
        prevnodepool.recylestrategy = 0;
        prevnodepool.WriteEnd = n32::INFINITY;
        prevnodepool.ReadEnd = n32::INFINITY;
    }
    // poolsize
    if pipeprm.currpoolsize.is_finite() {
        prevnodepool.poolsize = pipeprm.currpoolsize.clone();
    }
    // keepbottom
    if pipeprm.currkeepbottom.is_finite() {
        prevnodepool.keepbottom = pipeprm.currkeepbottom.clone();
    }
    // basis
    if pipeprm.currdatabasis > 0 {
        prevnodepool.databasis = pipeprm.currdatabasis.clone() as usize;
    }

    // check could be carried
    let currdatabasis = prevnodepool.databasis;
    let nocarry = pipeprm.currresource != pipeprm.nextresource
        || currdatabasis != pipeprm.nextdatabasis as usize;
    // TODO: shall also check the gpu devices for multi-GPU, may be not needed now
    if nocarry {
        pipeprm.iscarried = false;
    }
    // carry asks
    if pipeprm.iscarried {
        // ask circulte
        pipeprm.nextcirculte = Some(pipeprm.currcirculte.unwrap());
        // ask objecttype
        pipeprm.nextobjecttype = pipeprm.objecttype.clone();
        // ask datasize
        pipeprm.nextdatasize = pipeprm.currdatasize.clone();

        // ask poolsize
        let poolsize = prevnodepool.poolsize;
        if pipeprm.nextpoolsize.is_finite() && poolsize >= n32::ZERO {
            pipeprm.nextpoolsize = poolsize.clone();
        }
        // ask keepbottom
        let keepbottom = prevnodepool.keepbottom;
        if pipeprm.nextkeepbottom.is_finite() && keepbottom >= n32::ZERO {
            pipeprm.nextkeepbottom = keepbottom.clone();
        }
        // ask basis (not really needed)
    }

    // the prevnodepool is released here
    drop(prevnodepool);

    true
}