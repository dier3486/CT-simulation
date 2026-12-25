// load raw data
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex};

use log::{error, info, warn};
use serde_json::{Value, Map};

use crate::recon::nodes::NodeBuffer;
use crate::recon::pipelinelib::nodestep::{nodepoststep, nodepriostep};
use crate::recon::{
    n32, CurrentStatus, Dataflow, PipePool, PoolData, Prmflow, PrmRaw, RawHead, Status, pipelinelib::PipeLineParam,
};
use crate::IO::bindata::{cfgmatchrule, unpack_raw_views, unwrap_bincfg};
use crate::IO::config;

pub(crate) fn loadrawdataprepare(dataflow: &mut Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> bool {
    let nodename = status.nodename.clone();
    let (npixel, nslice) = detector_shape(prmflow);
    let Some(pipeprm) = prmflow
        .pipe
        .nodes
        .get_mut(&nodename)
        .and_then(|node| node.pipelineprm_asmut())
    else {
        return true;
    };

    // first node reads packed file bytes into its own pool (nodename, nodename)
    pipeprm.kernellevel = 1;
    pipeprm.inputminlimit = n32::ZERO;
    pipeprm.inputobjecttype = "inputbuffer".to_string();
    pipeprm.objecttype = "inputbuffer".to_string();
    pipeprm.nextobjecttype = "rawdata".to_string();
    if prmflow.protocol.rawdatasize > 0 {
        pipeprm.currdatasize = n32::new(prmflow.protocol.rawdatasize as i32);
    }

    // let viewnumber = prmflow.protocol.viewnumber.to_usize(0);
    let viewnumber_pershot = prmflow.protocol.viewnumber;
    let maxviewnumber = prmflow.system.maxviewnumber;
    let startshot = if prmflow.protocol.startshot.is_finite() && prmflow.protocol.startshot >= n32::ZERO {
        prmflow.protocol.startshot
    } else {
        n32::ZERO
    };
    let mut shotnumber = prmflow.protocol.shotnumber;
    if shotnumber.is_pos_infinity() {
        shotnumber = (maxviewnumber + n32::new(1)) / viewnumber_pershot;
    }
    let startview = prmflow.protocol.startview;
    // let datablock = prmflow.protocol.datablock.max(1);
    // end shot
    let endshot = startshot + shotnumber - n32::new(1);

    // viewpershot
    let viewpershot = if shotnumber.is_finite() && shotnumber > n32::ZERO {
        // viewnumber vec in length of shotnumber
        vec![viewnumber_pershot; shotnumber.to_usize(1)].to_vec()
    } else {
        vec![viewnumber_pershot; 1].to_vec()
    };
    let mut filereadpoint = if startshot==n32::ZERO {
        startview.get().unwrap_or(0) as usize
    } else {
        (viewnumber_pershot * startshot + startview).get().unwrap_or(0) as usize
    };
    // I know the prmflow.protocol.viewnumber is the view number per shot for axial, 
    // and for helical only one shot once.
    let viewnumber_total = if shotnumber.is_finite() {
        viewnumber_pershot * shotnumber - startview
    } else {
        n32::INFINITY
    };

    // nview = min(viewnumber_total, maxviewnumber)
    let nview = if viewnumber_total <= maxviewnumber {
        viewnumber_total
    } else {
        maxviewnumber 
    };
    
    // restartview
    let restartview = prmflow.system.restartview;

    // online
    let online = prmflow.protocol.online;

    // pipeline
    if npixel > 0 && nslice > 0 {
        pipeprm.nextdatasize = n32::new((npixel * nslice) as i32);
    }
    let rawdatastyle = if prmflow.protocol.rawdatastyle.is_empty() {
        "24bit".to_string()
    } else {
        prmflow.protocol.rawdatastyle.clone()
    };
    pipeprm.nextobjecttype = "rawdata".to_string();
    pipeprm.objecttype = "inputbuffer".to_string();
    if online {
        pipeprm.currpoolsize = n32::new(prmflow.system.inputbuffersize as i32);
    } else {
        pipeprm.currpoolsize = n32::ZERO;
    }
    // set outputmaxlimit = 128 (to be configure)
    pipeprm.outputmaxlimit = n32::new(512);
    // first-node pool (loadrawdata, loadrawdata) is file-backed; keep it circulating
    pipeprm.currcirculte = Some(true);

    // drop pipeprm;
    let _ = pipeprm;

    prmflow.raw = PrmRaw {
        online,
        startview,
        viewnumber: viewnumber_total,
        Nview: nview,
        restartview,
        rawdatastyle,
        rawdatasize: prmflow.protocol.rawdatasize,
        Npixel: npixel,
        Nslice: nslice,
    };

    println!("loadrawdataprepare: prmflow.raw: {:#?}", prmflow.raw);

    dataflow.bufferresource.insert(
        nodename,
        Arc::new(Mutex::new(NodeBuffer::LoadRawData(LoadRawDataBuffer::default()))),
    );
    // save the filereadpoint in NodeBuffer
    if let Some(nodebuffer) = dataflow.bufferresource.get(&status.nodename) {
        let mut nodebuffer = nodebuffer.lock().unwrap();
        if let NodeBuffer::LoadRawData(buffer) = &mut *nodebuffer {
            buffer.filereadpoint = filereadpoint;
            buffer.ishot = 1;
            buffer.viewpershot = viewpershot.clone();
        }
    }

    true
}

pub(crate) fn loadrawdatarun(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    loadrawdatarun_inner(dataflow, prmflow, status);
    status.jobrunning = false;
}

fn loadrawdatarun_inner(dataflow: &Dataflow, prmflow: &Prmflow, status: &mut CurrentStatus) {
    let nodename = status.nodename.clone();
    
    let online = prmflow.raw.online;

    // info!("[loadrawdatarun] nodename: {}", nodename);

    if !online {
        if prmflow.protocol.rawdata.is_empty() {
            status.jobdone = 5;
            return;
        }
        if !Path::new(&prmflow.protocol.rawdata).is_file() {
            status.Err(101, "[readrawdata] rawdata file not exist.");
            return;
        }
    } else {
        // not support yet, to be implemented
        status.Err(100, "[readrawdata] online rawdata not supported yet.");
        return;
    }

    let Some(nodebuffer) = dataflow.bufferresource.get(&nodename) else {
        status.Err(101, "[readrawdata] loadrawdata buffer is missing.");
        return;
    };
    let mut nodebuffer = nodebuffer.lock().unwrap();
    let filereadpoint = match &mut *nodebuffer {
        NodeBuffer::LoadRawData(buffer) => buffer.filereadpoint,
        _ => {
            status.Err(101, "[readrawdata] loadrawdata buffer is missing.");
            return;
        }
    };

    // open the rawdata file and move to the filereadpoint
    let viewbytes = prmflow.raw.rawdatasize;
    let mut file = match File::open(&prmflow.protocol.rawdata) {
        Ok(file) => file,
        Err(err) => {
            status.Err(101, format!("[readrawdata] {}", err));
            return;
        }
    };
    if let Err(err) = file.seek(SeekFrom::Start((filereadpoint.saturating_mul(viewbytes)) as u64)) {
        status.Err(101, format!("[readrawdata] {}", err));
        return;
    }
    // check how many views can be read after the filereadpoint (do not read the file, just check the file size)
    let file_size = match file.metadata() {
        Ok(meta) => meta.len(),
        Err(err) => {
            status.Err(101, format!("[readrawdata] {}", err));
            return;
        }
    };
    let totalviews = file_size as usize / viewbytes.max(1);
    let availnumber = totalviews.saturating_sub(filereadpoint);

    // hidden node: next pool, shot start, carry node
    // nextnode is set in recon_access
    if status.nextnode.is_empty() {
        status.Err(100, "[readrawdata] nextnode is empty.");
        return;
    }
    if status.nextnode == "NULL" {
        warn!("[readrawdata] the readrawdata should not be the last node!");
    }
    let nextnode = status.nextnode.clone();

    let curr_arc = dataflow
        .pipepool
        .get(&(nodename.clone(), nodename.clone()))
        .and_then(|pools| pools.first())
        .cloned();
    let next_arc = dataflow
        .pipepool
        .get(&(nodename.clone(), nextnode.clone()))
        .and_then(|pools| pools.first())
        .cloned();

    let outputmaxlimit = prmflow
        .pipe
        .nodes
        .get(&nodename)
        .and_then(|n| n.pipelineprm())
        .map(|p| n32_i32(p.outputmaxlimit))
        .unwrap_or(i32::MAX);

    dataflow.print_pool_points_of("loadrawdata", "loadrawdata");
    dataflow.print_pool_points_of("loadrawdata", "Log2");

    let mut writenum = 0usize;
    if let (Some(curr_arc), Some(next_arc)) = (curr_arc, next_arc) {
        let next_stuck = next_arc.lock().unwrap().WriteStuck;
        if !next_stuck {
            let mut currpool = curr_arc.lock().unwrap();
            let mut nextpool = next_arc.lock().unwrap();
            let isshotstart = currpool.ReadPoint == currpool.ReadStart
                || n32_i32(currpool.ReadPoint) > n32_i32(currpool.ReadEnd);
            status.pipeline.isshotstart = isshotstart && nextpool.isshotstart;

            if isshotstart {
                let (ishot, viewpershot) = match &mut *nodebuffer {
                    NodeBuffer::LoadRawData(buffer) => (buffer.ishot.max(1), buffer.viewpershot.clone()),
                    _ => (1, Vec::new()),
                };
                let mut nviewcurrshot = if viewpershot.len() <= 1 {
                    n32_i32(*viewpershot.first().unwrap_or(&prmflow.protocol.viewnumber))
                } else {
                    n32_i32(*viewpershot.get(ishot - 1).unwrap_or(&prmflow.protocol.viewnumber))
                };
                if ishot == 1 {
                    let startview = n32_i32(prmflow.raw.startview);
                    let startview = if startview <= 0 { 1 } else { startview };
                    nviewcurrshot = nviewcurrshot - startview + 1;
                }
                let nviewcurrshot = nviewcurrshot.max(0);

                currpool.ReadStart = currpool.ReadPoint;
                currpool.ReadEnd = n32::new(n32_i32(currpool.ReadStart) + nviewcurrshot - 1);

                nextpool.WriteStart = nextpool.WritePoint;
                nextpool.WriteEnd = n32::new(n32_i32(nextpool.WriteStart) + nviewcurrshot - 1);
                nextpool.ReadPoint = nextpool.WritePoint;
                nextpool.ReadStart = nextpool.ReadPoint;
                nextpool.ReadEnd = n32::new(n32_i32(nextpool.ReadStart) + nviewcurrshot - 1);
                nextpool.AvailPoint = n32::new(n32_i32(nextpool.ReadPoint) - 1);

                if let NodeBuffer::LoadRawData(buffer) = &mut *nodebuffer {
                    buffer.ishot = ishot + 1;
                }
            }

            let nextpoolleft = pool_space_left(&nextpool);
            status.carrynode = if nextpool.iscarried && !nextpool.carrynode_matlab.is_empty() {
                nextpool.carrynode_matlab.clone()
            } else {
                nextnode.clone()
            };
            // writenum = min(nextpoolleft, AvailNumber, outputmaxlimit)
            writenum = nextpoolleft
                .min(availnumber as i32)
                .min(outputmaxlimit)
                .max(0) as usize;
            let write_point = n32_i32(nextpool.WritePoint);
            let carried = nextpool.iscarried;
            let carry_key = (nextpool.carrypool.0.clone(), nextpool.carrypool.1.clone());
            drop(nextpool);
            drop(currpool);

            if writenum > 0 {
                if viewbytes == 0 {
                    status.Err(101, "[readrawdata] rawdatasize is 0.");
                    return;
                }
                // read the packed data from the file
                let mut packeddata = vec![0u8; writenum.saturating_mul(viewbytes)];
                let nbytes = match file.read(&mut packeddata) {
                    Ok(n) => n,
                    Err(err) => {
                        status.Err(101, format!("[readrawdata] {}", err));
                        return;
                    }
                };
                let readviewnum = nbytes / viewbytes;
                packeddata.truncate(readviewnum.saturating_mul(viewbytes));

                // match the bincfg, or copy it from the buffer
                let bincfg = match &mut *nodebuffer {
                    NodeBuffer::LoadRawData(buffer) => match load_raw_bincfg(prmflow, buffer) {
                        Ok(cfg) => cfg,
                        Err(err) => {
                            status.Err(101, format!("[readrawdata] {}", err));
                            return;
                        }
                    },
                    _ => {
                        status.Err(101, "[readrawdata] loadrawdata buffer is missing.");
                        return;
                    }
                };
                // unpack the packed data into unpacked views
                let unpackedviews = match unpack_raw_views(&packeddata, &bincfg, viewbytes, readviewnum) {
                    Ok(views) => views,
                    Err(err) => {
                        status.Err(106, format!("[readrawdata] {}", err));
                        return;
                    }
                };

                // find out the destination pool then get the lock
                let dest_arc = if carried {
                    dataflow
                        .pipepool
                        .get(&carry_key)
                        .and_then(|pools| pools.first())
                        .cloned()
                        .unwrap_or_else(|| next_arc.clone())
                } else {
                    next_arc.clone()
                };
                let mut dest = dest_arc.lock().unwrap();
                if !matches!(dest.data, PoolData::Raw(_)) {
                    dest.data = PoolData::newraw();
                }
                // write the unpacked views to the destination pool
                if let Err(err) = write_unpacked_views(&mut dest, &unpackedviews, write_point) {
                    status.Err(106, format!("[readrawdata] {}", err));
                    return;
                }

                if let NodeBuffer::LoadRawData(buffer) = &mut *nodebuffer {
                    buffer.filereadpoint = buffer.filereadpoint.saturating_add(readviewnum);
                    buffer.viewread = buffer.viewread.saturating_add(readviewnum);
                }
                writenum = readviewnum;
            }
        } else {
            writenum = 0;
        }
    } else if nextnode == "NULL" {
        writenum = (availnumber as i32).min(outputmaxlimit).max(0) as usize;
    }

    status.pipeline.readnumber = writenum as i32;
    status.pipeline.writenumber = writenum as i32;
    status.pipeline.newAvail = writenum as i32;
    status.pipeline.Nexpand = 0;
    status.torunpoststep = true;

    // info!("writenum: {}", writenum);
    // info!("availnumber: {}", availnumber);

    if writenum == 0 && availnumber > 0 {
        if let Some(next_arc) = dataflow
            .pipepool
            .get(&(nodename.clone(), nextnode.clone()))
            .and_then(|p| p.first())
        {
            let p = next_arc.lock().unwrap();
            info!(
                "[loadrawdata] jobdone=6 fileavail={} writenum=0 WriteStuck={} space={} WP={} WE={} RP={} AP={} poolsize={} isshotstart={}",
                availnumber,
                p.WriteStuck,
                pool_space_left(&p),
                n32_i32(p.WritePoint),
                n32_i32(p.WriteEnd),
                n32_i32(p.ReadPoint),
                n32_i32(p.AvailPoint),
                n32_i32(p.poolsize),
                p.isshotstart
            );
        }
        status.jobdone = 6;
    } else if writenum < availnumber {
        status.jobdone = 2;
    } else {
        status.jobdone = 1;
    }

    if status.jobdone == 6 || status.jobdone == 0 {
        return;
    }

    nodepoststep(dataflow, prmflow, status);
}


fn write_unpacked_views(
    pool: &mut PipePool,
    views: &[crate::IO::bindata::UnpackedRawView],
    write_point: i32,
) -> Result<(), String> {
    let poolsize = n32_i32(pool.poolsize).max(0);
    let datasize = pool.datasize.max(views.first().map(|v| v.rawdata.len()).unwrap_or(0));
    match &mut pool.data {
        PoolData::Raw(raw) => {
            if raw.rawhead.len() < poolsize as usize {
                raw.rawhead.resize(poolsize as usize, RawHead::default());
            }
            if raw.rawdata.len() < (poolsize as usize).saturating_mul(datasize) {
                raw.rawdata
                    .resize((poolsize as usize).saturating_mul(datasize), 0.0);
            }
            for (i, view) in views.iter().enumerate() {
                let slot = pool_slot(write_point + i as i32, poolsize, pool.circulatemode)
                    .ok_or_else(|| "rawdata pool write overflow".to_string())?;
                raw.rawhead[slot] = rawhead_from_v2(&view.header);
                let dst = slot.saturating_mul(datasize);
                let n = view.rawdata.len().min(datasize);
                if dst + n <= raw.rawdata.len() {
                    raw.rawdata[dst..dst + n].copy_from_slice(&view.rawdata[..n]);
                }
            }
        }
        _ => return Err("next pool is not rawdata".to_string()),
    }
    pool.datasize = datasize;
    Ok(())
}

fn rawhead_from_v2(header: &Map<String, Value>) -> RawHead {
    let angle = json_i64(header, "angle");
    let angle_count = json_i64(header, "angle_count_per_circle").max(1);
    RawHead {
        ReadingNumber: json_i64(header, "sample_num"),
        ShotNumber: json_i64(header, "sample_signal_count"),
        IntegrationTime: json_i64(header, "integration_time") / 8,
        AngleEncoder: angle.rem_euclid(angle_count),
        TableEncoder: json_i64(header, "corrected_position"),
        TableGear: json_i64(header, "running_state"),
        mA: json_f32(header, "xray_current") / 1000.0,
        KV: json_f32(header, "xray_voltage") / 1000.0,
    }
}

fn load_raw_bincfg(prmflow: &Prmflow, buffer: &mut LoadRawDataBuffer) -> Result<Map<String, Value>, String> {
    if !buffer.formatcfg.is_empty() {
        return Ok(buffer.formatcfg.clone());
    }
    let (cfgfile, versionflag) = match_raw_cfg(prmflow)?;
    let cfg = config::readcfgfile(&cfgfile).map_err(|e| e.to_string())?;
    let bincfg = unwrap_bincfg(&cfg).map_err(|e| e.to_string())?.clone();
    buffer.formatcfg = bincfg.clone();
    buffer.formatversion = versionflag;
    Ok(bincfg)
}

fn match_raw_cfg(prmflow: &Prmflow) -> Result<(String, String), String> {
    let cfgfile = cfgmatchrule(&prmflow.protocol.rawdata, &prmflow.iostandard).map_err(|e| e.to_string())?;
    let versionflag = Path::new(&prmflow.protocol.rawdata)
        .file_stem()
        .and_then(|s| s.to_str())
        .and_then(|stem| stem.rsplit('_').next())
        .unwrap_or("v0")
        .to_string();
    Ok((cfgfile, versionflag))
}

fn detector_shape(prmflow: &Prmflow) -> (usize, usize) {
    let Some(detector) = prmflow.system.detector.as_object() else {
        return (0, 0);
    };
    let npixel = detector.get("Npixel").and_then(|v| v.as_u64()).unwrap_or(0) as usize;
    let nslice = detector
        .get("Nmergedslice")
        .or_else(|| detector.get("Nslice"))
        .and_then(|v| v.as_u64())
        .unwrap_or(0) as usize;
    (npixel, nslice)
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

fn pool_space_left(pool: &PipePool) -> i32 {
    if pool.WriteStuck {
        return 0;
    }
    let write_point = n32_i32(pool.WritePoint);
    let write_end = n32_i32(pool.WriteEnd);
    // 0-based slots are WritePoint .. min(WriteEnd, poolsize-1)
    let left = if pool.circulatemode {
        write_end - write_point + 1
    } else {
        write_end.min(n32_i32(pool.poolsize) - 1) - write_point + 1
    };
    left.max(0)
}

fn json_i64(header: &Map<String, Value>, key: &str) -> i64 {
    header
        .get(key)
        .and_then(|v| v.as_i64().or_else(|| v.as_u64().map(|n| n as i64)).or_else(|| v.as_f64().map(|n| n as i64)))
        .unwrap_or(0)
}

fn json_f32(header: &Map<String, Value>, key: &str) -> f32 {
    header
        .get(key)
        .and_then(|v| v.as_f64().or_else(|| v.as_i64().map(|n| n as f64)).or_else(|| v.as_u64().map(|n| n as f64)))
        .unwrap_or(0.0) as f32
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

#[derive(Debug, Default)]
pub(crate) struct LoadRawDataBuffer {
    filereadpoint: usize,
    viewread: usize,
    ishot: usize,
    viewpershot: Vec<n32>,
    formatcfg: Map<String, Value>,
    formatversion: String,
}
