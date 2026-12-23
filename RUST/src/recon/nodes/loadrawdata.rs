// load raw data
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use log::{error, info};
use serde_json::{Value, Map};

use crate::recon::pipelinelib::nodestep::{nodepoststep, nodepriostep};
use crate::recon::{
    n32, Dataflow, PipePool, PoolData, Prmflow, PrmRaw, RawHead, Status, pipelinelib::PipeLineParam,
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

    let viewnumber = prmflow.protocol.viewnumber;
    let shotnumber = prmflow.protocol.shotnumber.max(1);
    let startview = prmflow.protocol.startview.max(1);
    let datablock = prmflow.protocol.datablock.max(1);
    let viewnumber_total = viewnumber.saturating_mul(shotnumber);
    let nview = viewnumber_total.saturating_sub(startview.saturating_sub(1));
    let nblock = if nview == 0 { 1 } else { nview.div_ceil(datablock) };
    let mut datablocksize = vec![datablock; nblock];
    if nview > 0 {
        let last = nview - datablock * (nblock - 1);
        if let Some(slot) = datablocksize.last_mut() {
            *slot = last;
        }
        let max_block = *datablocksize.iter().max().unwrap_or(&datablock);
        pipeprm.currpoolsize = n32::new(max_block.saturating_mul(4).min(nview) as i32);
    }

    if npixel > 0 && nslice > 0 {
        pipeprm.nextdatasize = n32::new((npixel * nslice) as i32);
    }
    let rawdatastyle = if prmflow.protocol.rawdatastyle.is_empty() {
        "24bit".to_string()
    } else {
        prmflow.protocol.rawdatastyle.clone()
    };
    drop(pipeprm);

    prmflow.raw = PrmRaw {
        startview,
        viewnumber: viewnumber_total,
        Nview: nview,
        Nblock: nblock,
        iblock: 1,
        datablocksize,
        viewread: 0,
        filereadpoint: startview,
        rawdatastyle,
        Npixel: npixel,
        Nslice: nslice,
        formatversion: String::new(),
    };

    let _ = (dataflow, status);
    true
}

pub(crate) fn loadrawdatarun(dataflow: &Dataflow, prmflow: &mut Prmflow, status: &mut Status) {
    let nodename = status.nodename.clone();
    if prmflow.protocol.rawdata.is_empty() {
        status.jobdone = 5;
        return;
    }
    if !Path::new(&prmflow.protocol.rawdata).is_file() {
        status.jobdone = 0;
        status.errorcode = 101;
        status.errormessage = "[readrawdata] rawdata file not exist.".to_string();
        return;
    }

    let pipeline_onoff = status
        .pipeline
        .get_node(&nodename)
        .map(|n| n.pipeline_onoff)
        .unwrap_or(true);
    status.currentjob.pipeline_onoff = pipeline_onoff;

    let mut readviewnum = 0usize;
    let mut viewnum = 0usize;
    if prmflow.raw.iblock <= prmflow.raw.Nblock {
        let iblock = prmflow.raw.iblock;
        viewnum = prmflow.raw.datablocksize.get(iblock - 1).copied().unwrap_or(0);
        match read_block_into_inputbuffer(dataflow, prmflow, &nodename, viewnum) {
            Ok(n) => readviewnum = n,
            Err(err) => {
                status.jobdone = 0;
                status.errorcode = 101;
                status.errormessage = format!("[readrawdata] {}", err);
                error!("[loadrawdata] {}", status.errormessage);
                return;
            }
        }
        prmflow.raw.viewread += readviewnum;
        prmflow.raw.iblock = iblock + 1;
        prmflow.raw.filereadpoint += readviewnum;
    }

    if prmflow.raw.iblock <= prmflow.raw.Nblock {
        status.jobdone = 2;
    } else {
        status.jobdone = 1;
    }
    if viewnum > 0 && readviewnum < viewnum {
        status.jobdone = 1;
        status.errorcode = 106;
        status.errormessage = "[readrawdata] unexpected file end.".to_string();
    }

    if !pipeline_onoff {
        return;
    }

    nodepriostep(dataflow, prmflow, status);
    if status.currentjob.topass {
        return;
    }

    if let Err(err) = unpack_kernel(dataflow, prmflow, status) {
        status.jobdone = 0;
        status.errorcode = 106;
        status.errormessage = format!("[readrawdata] {}", err);
        error!("[loadrawdata] {}", status.errormessage);
        return;
    }

    nodepoststep(dataflow, prmflow, status);

    if status.jobdone == 0 {
        return;
    }
    if status.currentjob.pipeline.writenumber == 0 && current_avail(dataflow, status, &nodename) > 0 {
        status.jobdone = 6;
    } else if prmflow.raw.iblock <= prmflow.raw.Nblock
        || status.currentjob.pipeline.writenumber < status.currentjob.pipeline.readnumber
    {
        status.jobdone = 2;
    }
}

fn current_avail(dataflow: &Dataflow, _status: &Status, nodename: &str) -> i32 {
    dataflow
        .pipepool
        .get(&(nodename.to_string(), nodename.to_string()))
        .and_then(|pools| pools.first())
        .map(|pool| {
            let pool = pool.lock().unwrap();
            n32_i32(pool.AvailPoint) - n32_i32(pool.ReadPoint) + 1
        })
        .unwrap_or(0)
}

fn read_block_into_inputbuffer(
    dataflow: &Dataflow,
    prmflow: &mut Prmflow,
    nodename: &str,
    viewnum: usize,
) -> Result<usize, String> {
    if viewnum == 0 {
        return Ok(0);
    }
    let viewbytes = packed_viewbytes(prmflow)?;
    let skip = prmflow.raw.filereadpoint.saturating_sub(1);
    let mut file = File::open(&prmflow.protocol.rawdata).map_err(|e| e.to_string())?;
    file.seek(SeekFrom::Start((skip * viewbytes) as u64))
        .map_err(|e| e.to_string())?;
    let mut packed = vec![0u8; viewnum.saturating_mul(viewbytes)];
    let nbytes = file.read(&mut packed).map_err(|e| e.to_string())?;
    let readviewnum = nbytes / viewbytes;
    packed.truncate(readviewnum.saturating_mul(viewbytes));

    let Some(pool_arc) = dataflow
        .pipepool
        .get(&(nodename.to_string(), nodename.to_string()))
        .and_then(|pools| pools.first())
        .cloned()
    else {
        return Err("first-node InputBuffer pool is missing".to_string());
    };
    let mut pool = pool_arc.lock().unwrap();
    write_packed_views(&mut pool, &packed, viewbytes, readviewnum)?;
    info!(
        "[loadrawdata] read {} views from {}, filereadpoint {}",
        readviewnum, prmflow.protocol.rawdata, prmflow.raw.filereadpoint
    );
    Ok(readviewnum)
}

fn packed_viewbytes(prmflow: &mut Prmflow) -> Result<usize, String> {
    if prmflow.protocol.rawdatasize > 0 {
        return Ok(prmflow.protocol.rawdatasize);
    }
    let cfgfile = cfgmatchrule(&prmflow.protocol.rawdata, &prmflow.iostandard).map_err(|e| e.to_string())?;
    let cfg = config::readcfgfile(&cfgfile).map_err(|e| e.to_string())?;
    let bincfg = unwrap_bincfg(&cfg).map_err(|e| e.to_string())?;
    let mut file = File::open(&prmflow.protocol.rawdata).map_err(|e| e.to_string())?;
    let mut header = vec![0u8; 256];
    let n = file.read(&mut header).map_err(|e| e.to_string())?;
    header.truncate(n);
    let views = unpack_raw_views(&header, bincfg, header.len().max(1), 1).map_err(|e| e.to_string())?;
    let first = views.first().ok_or_else(|| "empty rawdata file".to_string())?;
    let width = json_usize(&first.header, "img_width");
    let height = json_usize(&first.header, "img_height");
    let bpp = json_usize(&first.header, "bytes_per_pixel").max(1);
    let board = json_usize(&first.header, "one_board_info_byte_size");
    let boards = json_usize(&first.header, "board_count");
    let size = 160 + board.saturating_mul(boards) + width.saturating_mul(height).saturating_mul(bpp);
    if size == 0 {
        Err("could not determine raw view size".to_string())
    } else {
        Ok(size)
    }
}

fn write_packed_views(
    pool: &mut PipePool,
    packed: &[u8],
    viewbytes: usize,
    nview: usize,
) -> Result<(), String> {
    let poolsize = n32_i32(pool.poolsize).max(0) as usize;
    let write_point = n32_i32(pool.WritePoint);
    match &mut pool.data {
        PoolData::InputBuffer(buf) => {
            if buf.data.len() < poolsize.saturating_mul(viewbytes) {
                buf.data.resize(poolsize.saturating_mul(viewbytes), 0);
            }
            for i in 0..nview {
                let slot = if pool.circulatemode {
                    (write_point + i as i32).rem_euclid(poolsize.max(1) as i32) as usize
                } else {
                    (write_point + i as i32) as usize
                };
                if slot >= poolsize {
                    return Err("InputBuffer write overflow".to_string());
                }
                let dst = slot.saturating_mul(viewbytes);
                let src = i.saturating_mul(viewbytes);
                if dst + viewbytes <= buf.data.len() && src + viewbytes <= packed.len() {
                    buf.data[dst..dst + viewbytes].copy_from_slice(&packed[src..src + viewbytes]);
                }
            }
        }
        _ => return Err("first-node pool is not InputBuffer".to_string()),
    }
    pool.datasize = viewbytes;
    pool.prevWritePoint = pool.WritePoint;
    pool.WritePoint = n32::new(write_point + nview as i32);
    pool.AvailPoint = n32::new(n32_i32(pool.AvailPoint) + nview as i32);
    Ok(())
}

fn unpack_kernel(dataflow: &Dataflow, prmflow: &mut Prmflow, status: &mut Status) -> Result<(), String> {
    let nodename = status.nodename.clone();
    let readnumber = status.currentjob.pipeline.readnumber.max(0) as usize;
    if readnumber == 0 {
        return Ok(());
    }
    let nextnode = status.pipeline.get_next_nodename(&nodename);
    if nextnode == "NULL" {
        return Ok(());
    }

    let curr_arc = dataflow
        .pipepool
        .get(&(nodename.clone(), nodename.clone()))
        .and_then(|pools| pools.first())
        .cloned()
        .ok_or_else(|| "first-node InputBuffer pool is missing".to_string())?;
    let next_arc = dataflow
        .pipepool
        .get(&(nodename.clone(), nextnode.clone()))
        .and_then(|pools| pools.first())
        .cloned()
        .ok_or_else(|| "next rawdata pool is missing".to_string())?;

    let (packed, viewbytes, read_point, curr_size, curr_circ) = {
        let curr = curr_arc.lock().unwrap();
        let packed = match &curr.data {
            PoolData::InputBuffer(buf) => buf.data.clone(),
            _ => return Err("first-node pool is not InputBuffer".to_string()),
        };
        (
            packed,
            curr.datasize.max(1),
            n32_i32(curr.ReadPoint),
            n32_i32(curr.poolsize),
            curr.circulatemode,
        )
    };

    let mut view_bytes = Vec::with_capacity(readnumber.saturating_mul(viewbytes));
    for i in 0..readnumber {
        let slot = pool_slot(read_point + i as i32, curr_size, curr_circ)
            .ok_or_else(|| "InputBuffer read overflow".to_string())?;
        let src = slot.saturating_mul(viewbytes);
        if src + viewbytes > packed.len() {
            return Err("InputBuffer view is short".to_string());
        }
        view_bytes.extend_from_slice(&packed[src..src + viewbytes]);
    }

    if prmflow.raw.formatversion.is_empty() {
        let (_cfgfile, versionflag) = match_raw_cfg(prmflow)?;
        prmflow.raw.formatversion = versionflag;
    }
    let (cfgfile, _) = match_raw_cfg(prmflow)?;
    let cfg = config::readcfgfile(&cfgfile).map_err(|e| e.to_string())?;
    let bincfg = unwrap_bincfg(&cfg).map_err(|e| e.to_string())?;
    let views = unpack_raw_views(&view_bytes, bincfg, viewbytes, readnumber).map_err(|e| e.to_string())?;
    if views.len() != readnumber {
        return Err(format!("unpacked {} views, expected {}", views.len(), readnumber));
    }
    if let (Some(first), Some(last)) = (views.first(), views.last()) {
        let first_head = rawhead_from_v2(&first.header);
        let last_head = rawhead_from_v2(&last.header);
        println!(
            "loadrawdata unpacked {} views: ReadingNumber {}..{}, KV={} mA={}, rawdata[0]={}",
            views.len(),
            first_head.ReadingNumber,
            last_head.ReadingNumber,
            first_head.KV,
            first_head.mA,
            first.rawdata.first().copied().unwrap_or(0.0)
        );
    }

    let carry_arc = {
        let next = next_arc.lock().unwrap();
        if next.iscarried {
            dataflow
                .pipepool
                .get(&(next.carrypool.0.clone(), next.carrypool.1.clone()))
                .and_then(|pools| pools.first())
                .cloned()
                .unwrap_or_else(|| next_arc.clone())
        } else {
            next_arc.clone()
        }
    };

    let write_point = n32_i32(next_arc.lock().unwrap().WritePoint);
    let mut carry = carry_arc.lock().unwrap();
    write_unpacked_views(&mut carry, &views, write_point)?;
    Ok(())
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

fn match_raw_cfg(prmflow: &Prmflow) -> Result<(String, String), String> {
    let cfgfile = cfgmatchrule(&prmflow.protocol.rawdata, &prmflow.iostandard).map_err(|e| e.to_string())?;
    let versionflag = Path::new(&prmflow.protocol.rawdata)
        .file_stem()
        .and_then(|s| s.to_str())
        .and_then(|stem| stem.rsplit('_').next())
        .unwrap_or("v2.0")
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
    v.get().unwrap_or(0)
}

fn json_i64(header: &Map<String, Value>, key: &str) -> i64 {
    header
        .get(key)
        .and_then(|v| v.as_i64().or_else(|| v.as_u64().map(|n| n as i64)).or_else(|| v.as_f64().map(|n| n as i64)))
        .unwrap_or(0)
}

fn json_usize(header: &Map<String, Value>, key: &str) -> usize {
    json_i64(header, key).max(0) as usize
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
