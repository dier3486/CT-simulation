use std::fmt::{Debug, Pointer};
use std::io::{self, Write};
use std::ops::Add;
use std::sync::{Arc, Mutex, atomic::{AtomicU16, Ordering}, mpsc};
use regex::Regex;
use std::{process::Command, thread, time::Duration};
use std::collections::VecDeque;
// use tokio::sync::RwLock; 
use std::{cmp, println};
use std::num::Wrapping;
use std::fs::read_to_string;
extern crate serde;
extern crate serde_json;
use serde_json::{Value, Map};

// to use log4rs
use log::{error, info, trace};

// pub
use crate::recon;
use crate::recon::{pipelinelib::threadpool, BitReg};
use crate::IO::config;

static IOTHREADNUMBER :usize = 2;

// matlab CTrecon+
pub fn reconprocess(rx: mpsc::Receiver<String>, ps: BitReg) {
    let mut ctrecon = CTrecon::new();

    // let mut pfun = Processfun::new();
    let buffer_slicesize = 2;
    let buffer_slicenum = 16;

    // let mut d1: VecDeque<i32>= VecDeque::from(vec!(0, 10));
    // let mut a: Vec<i32> = vec!(0, 10);
    // let a: Vec<i32> = vec![0; buffer_slicesize];
    //let b = vec![vec![0; buffer_slicesize]; buffer_slicenum];

    let mut threadpool_io: threadpool::ThreadPool = threadpool::ThreadPool::new(IOTHREADNUMBER);

    loop {
        // set status on ready
        ps.busyprompt_set(false);
        ps.working_set(false);
        // get cmd from reconshell
        let received = rx.recv().unwrap();
        // Got a command, set status on busy
        ps.busyprompt_set(true);
        ps.working_set(true);
        // call shellwords::split
        let cmd_split = shellwords::split(received.trim()).unwrap();
        if cmd_split.len() > 0 {
            match cmd_split[0].as_str() {
                // to quit
                "quit" => {
                    // set recon-process status on 0
                    ps.clear();
                    break;
                }
                // sleep a while
                "sleep" | "reconsleep" => {
                    let mut t: u64 = 0;
                    if cmd_split.len() > 1 {
                        let re = Regex::new(r#"^\d+"#).unwrap();
                        let x = re.find(cmd_split[1].as_str())
                            .map(|x| x.as_str());
                        t = match x {
                            Some(s) => s.parse::<u64>().unwrap_or(0),
                            None => 0,
                        };
                    }
                    info!("recon sleeping {:?}ms...", t);
                    ps.busyprompt_set(false);
                    thread::sleep(Duration::from_millis(t));
                }
                // write something to log file
                "info" => {
                    let info = cmd_split[1..].join(" ");
                    info!("info: {}", info);
                }
                // IO test
                "IOtest" => {
                    ctrecon.seriesinitial();

                    ctrecon.inputwith_capacity(buffer_slicesize, buffer_slicenum);
                    let numbers: Vec<u8> = (1..=buffer_slicesize as u8 * 8).collect();
                    let r1 = ctrecon.tickinputwritor_test(numbers, buffer_slicesize, 1000);
                    thread::sleep(Duration::from_millis(5));
                    let mut outnum: Vec<u8> = vec![0; buffer_slicesize * 8];
                    let r2 = ctrecon.readinput_test(outnum, buffer_slicesize * 8);

                    println!("IOtest: {r1}, {r2}");
                    ctrecon.releaseiothreadpool();
                } 
               
                // load protocol, it's a real deal NOT test
                "loadprotocol" | "lp" => {
                    if ps.error() {
                        println!("recon error, please clean error first");
                        info!("Fobiddened: {}", received);
                        continue;
                    }
                    if cmd_split.len() > 1 {
                        if ctrecon.loadprotocol(&cmd_split[1]) {
                            println!("Failed to load protocol {}", cmd_split[1]);
                            ps.error_set(true);
                        }
                    }
                }
                // series
                "series" => {
                    if ps.error() {
                        println!("recon error, please clean error first");
                        info!("Fobiddened: {}", received);
                        continue;
                    }
                    if cmd_split.len() > 1 {
                        // to set the series
                        ctrecon.seriesmove(&cmd_split[1]);
                    } 
                    println!("Series number: {}, current series: {}", ctrecon.Nseries, ctrecon.iseries);
                }
                // (set) rootid
                "rootid" => {
                    println!("root id: {}", ctrecon.rootid);
                }
                // series initial (it is the seriesinitial in CTrecon.m but not the reconinitial node)
                "initial" | "seriesinitial" => {
                    if ps.error() {
                        println!("recon error, please clean error first");
                        info!("Fobiddened: {}", received);
                        continue;
                    }
                    if ctrecon.seriesinitial() {
                        println!("Failed to initial series");
                        ps.error_set(true);
                    }
                }
                // replace rawdata file (shall after the seriesinitial)
                "replacerawdata" | "rawdata" => {
                    if cmd_split.len() > 1 {
                        ctrecon.replacerawdata(&cmd_split[1]);
                        //println!("replacerawdata: {:#?}", ctrecon.status.reconcfg);
                    }
                }
                // replace offset file (shall after the seriesinitial)
                "replaceoffset" | "offset" => {
                    if cmd_split.len() > 1 {
                        ctrecon.replaceoffset(&cmd_split[1]);
                        //println!("replacerawdata: {:#?}", ctrecon.status.reconcfg);
                    }
                }
                // series stop (drop)
                "stop" => {
                    ctrecon.releaseiothreadpool();
                    // threadpool_io.stop();
                }
                // run recon of current series
                "recon" => {
                    if ps.error() {
                        println!("recon error, please clean error first");
                        info!("Fobiddened: {}", received);
                        continue;
                    }
                    // We would move the dataflow and prmflow to the recon_access function, 
                    // because they shall be only used in the recon_access function. not now
                    let dataflow = Arc::new(recon::Dataflow::default());
                    let prmflow = Arc::new(recon::Prmflow::new());
                    recon::recon_access::recon_access(dataflow, prmflow, &mut ctrecon.status);
                    // the dataflow and prmflow shall be dropped here, after some debug work.
                }
                // clean error
                "clean" => {
                    ps.error_set(false);
                    info!("Cleaned error");
                }
                // unkown cmd
                _ => {
                    println!("Got unknown command: {cmd_split:?}");
                    //writeln!(std::io::stdout().lock(), "Got: {cmd_split:?}");
                    //io::stdout().flush().unwrap();
                    //thread::sleep(Duration::from_micros(10000));
                    //thread::sleep(Duration::from_millis(3000));
                }
            }
        }
        // done, I know the status will be set on ready
        //println!("Got: {:?}", cmd_split);
    }
}

#[derive(Debug, Default)]
struct CTrecon {
    reconcfg: Value,
    iseries: usize,
    Nseries: usize,
    rootid: String,
    threadpool_io: threadpool::ThreadPool,
    input_buffer: IObuffer,
    status: recon::Status,
}

impl CTrecon {
    pub fn new() -> CTrecon {
        CTrecon::default()
    }

    // load protocol
    pub fn loadprotocol(&mut self, configfile: &String) -> bool {
        // info
        info!("Loading protocol {}", configfile);

        // sample codes (like matlab)
        // let mut reconcfg = config::readcfgfile_sample(configfile).unwrap();
        // println!("{:#?}", reconcfg);
        // self.reconcfg = reconcfg["configure"].take();

        // call private loadprotocol
        self.reconcfg = loadprotocol_prv(configfile);

        // looking for the key "recon"
        if self.reconcfg.as_object().unwrap().contains_key("recon") {
            self.iseries = 0;
            if let Some(recon) = self.reconcfg["recon"].as_array() {
                self.Nseries = recon.len();
            } else {
                self.Nseries = 0;
            }
            // renew the status
            self.status = recon::Status::new(&self.rootid);

            // return success
            false
        } else {
            // println!("failed in loading protocol configure file {}", configfile);
            // return failed
            true
        }
    }

    // to set iseries
    pub fn seriesmove(&mut self, cmd: &String) {
        let ren = Regex::new(r#"^([0-9]+)"#).unwrap();
        let rep = Regex::new(r#"^\+([0-9]+)"#).unwrap();
        let rem = Regex::new(r#"^\-([0-9]+)"#).unwrap();
        if let Some(recmd) = ren.captures(cmd)
            .and_then(|caps| caps.get(1))
            .map(|m| m.as_str()) {
                let n:usize = recmd.parse().unwrap();
                self.iseries = cmp::min(n, self.Nseries);
                // if n <= self.Nseries {self.iseries = n;}.
                // And I know while the n==self.Nseries it means all the series are done.
        } else if let Some(recmd) = rep.captures(cmd)
            .and_then(|caps| caps.get(1))
            .map(|m| m.as_str()) {
            let n:usize = recmd.parse().unwrap();
            self.iseries = cmp::min(self.iseries.saturating_add(n), self.Nseries);
        } else if let Some(recmd) = rem.captures(cmd)
            .and_then(|caps| caps.get(1))
            .map(|m| m.as_str()) {
            let n:usize = recmd.parse().unwrap();
            self.iseries = self.iseries.saturating_sub(n);
        }
    }

    // set root id
    pub fn setrootid(&mut self, rootid: &String) -> bool {
        // the rootid shall like 123.222.333.444
        // we should check that here, if not return true (TBC)
        self.rootid = rootid.clone();
        false
    }

    // series initial
    pub fn seriesinitial(&mut self) -> bool {
        // copy the CTrecon.reconcfg.recon[iseries] to CTrecon.status.reconcfg
        // that could be comfusing: in recon jogs we use the status.reconcfg and the CTrecon.reconcfg 
        // is for loading the protocol configure files.
        if !self.status.seriesinitial(&self.reconcfg, self.iseries) {
            self.threadpool_io.renew(IOTHREADNUMBER);
            false
        } else {
            info!("Failed to initial series {}", self.iseries);
            true
        }
    }

    // replace rawdata file
    pub fn replacerawdata(&mut self, rawdatafile: &String) {
        self.status.reconcfg["rawdata"] = Value::String(rawdatafile.clone());
    }

    // replace offset file
    pub fn replaceoffset(&mut self, offsetfile: &String) {
        self.status.reconcfg["offset"] = Value::String(offsetfile.clone());
    }

    //IO bufber
    fn inputwith_capacity(&mut self, slicesize: usize, slicenum: usize) {
        self.input_buffer = IObuffer::new(slicesize, slicenum);
    }
    fn releaseiothreadpool(&mut self) {
        self.threadpool_io.stop();
    }
    // IO tests
    fn writeinput_test(&mut self, uin: Vec<u8>) -> bool {
        let writenum = self.input_buffer.writenum.clone();
        let readnum = self.input_buffer.readnum.clone();
        let data = self.input_buffer.data.clone();
        let writepoint = self.input_buffer.writepoint.clone();

        let u_len = uin.len() / self.input_buffer.slicesize;
        let slicenum = self.input_buffer.slicenum;
        let slicesize = self.input_buffer.slicesize;
        
        let r = self.threadpool_io.execute(move || {
            let mut writenum = writenum.lock().unwrap();
            let readnum = readnum.lock().unwrap();
            let mut writepoint = writepoint.lock().unwrap();
            let w = cmp::min(slicenum - (*writenum - *readnum).0, u_len);
            
            let mut wp = 0;
            if w > 0 {
                let mut data = data.lock().unwrap();
                if *writepoint + w <= slicenum {
                     data[*writepoint * slicesize..(*writepoint + w) * slicesize].copy_from_slice(&uin[0..w * slicesize]);
                } else {
                     let w1 = slicenum - *writepoint;
                     data[*writepoint * slicesize..(slicenum * slicesize)].copy_from_slice(&uin[0..w1 * slicesize]);
                    let w2 = w - w1;
                    data[0..w2 * slicesize].copy_from_slice(&uin[w1 * slicesize..w * slicesize]);
                }
                *writenum += w;
                *writepoint += w;
                if *writepoint >= slicenum {
                    *writepoint -= slicenum;
                }
                wp = *writepoint;
            }
            info!("writebuffer: {w} slices by {:?} end at writepoint: {wp}", uin);
            });
        r
    }
    fn tickinputwritor_test(&mut self, uin: Vec<u8>, ticklen: usize, tsleep: u64) -> bool {
        let u_len = uin.len() / self.input_buffer.slicesize;

        if u_len == 0 {
            return false;
        }
        let n = (u_len-1)/ticklen + 1;
        for i in 0..n {
            let uin_tick = uin[i*ticklen..(i+1)*ticklen].to_vec();
            let r = self.writeinput_test(uin_tick);
            if r {
                return false;
            }
            thread::sleep(Duration::from_micros(tsleep));
        }
        true
    }
    fn readinput_test(&mut self, mut uout: Vec<u8>, num: usize) -> usize {
        let readnum = self.input_buffer.readnum.clone();
        let writenum = self.input_buffer.writenum.clone();
        let writepoint = self.input_buffer.writepoint.clone();
        let data = self.input_buffer.data.clone();
        let slicenum = self.input_buffer.slicenum;
        let slicesize = self.input_buffer.slicesize;

        let ulen = uout.len() / slicesize;
        let mut rnum = num;
        if ulen < num {
            rnum = ulen;
        }

        let r = self.threadpool_io.execute(move || {
            let mut readnum = readnum.lock().unwrap();
            let writenum = writenum.lock().unwrap();
            let writepoint = writepoint.lock().unwrap();
            //let mut data = data.lock().unwrap();

            let readpoint : usize;
            if *writepoint >= (*writenum - *readnum).0 {
               readpoint = *writepoint - (*writenum - *readnum).0;
            } else {
               readpoint = *writepoint + slicenum - (*writenum - *readnum).0;
            }
            
            let r = cmp::min(slicenum - (*writenum - *readnum).0, rnum);
            if r > 0 {
                let data = data.lock().unwrap();
                if readpoint + r <= slicenum {
                    uout[0..r * slicesize].copy_from_slice(&data[readpoint  * slicesize..(readpoint + r) * slicesize]);
                    //data[readpoint..(readpoint + r * slicesize)].copy_from_slice(&uout[0..r * slicesize]);
                } else {
                    let r1 = slicenum - readpoint;
                    uout[0..r1 * slicesize].copy_from_slice(&data[readpoint  * slicesize..(readpoint + r1) * slicesize]);
                    let r2 = r - r1;
                    uout[r1 * slicesize..r * slicesize].copy_from_slice(&data[0..r2 * slicesize]);
                }
                *readnum += r;
            }
            info!("readbuffer: {r} slices {:?} from readpoint {:?}", uout, readpoint);
        });
        if r {
            return 0;
        } else {
            return rnum;
        }
    }



}

fn loadprotocol_prv(configfile: &String) -> Value {
    let mut r = Value::Object(Map::new());
    match config::readcfgfile(configfile) {
        Ok(protocol) => {
            // println!("protocol: {:#?}", protocol);
            // to &mut
            let protocol = &mut protocol.clone();
            // cleanpath
            let pathkey = ["configure", "path"];
            config::cleanpath(protocol, pathkey.to_vec());
            // take configure.recon
            if let Some(pobj) = protocol.as_object() {
                if pobj.contains_key("configure") {
                    // matlab: if reconcfg.recon not a cell do reconcfg.recon = num2cell(reconcfg.recon);
                    if let Some(a) = pobj["configure"]["recon"].as_object() {
                        protocol["configure"]["recon"] = Value::Array(vec!(Value::Object(a.clone())));
                    }
                    //println!("Path: {}", protocol["configure"]["recon"][0]["system"]);
                    r = protocol["configure"].clone()
                }
            }
        }
        Err(err) => {
            error!("Failed to load protocol configure file {}: {}", configfile, err);
            //println!("#2 {}", err);
        }
    }
    r
}

struct Processfun{
    input_buffer: IObuffer,
    threadpool: threadpool::ThreadPool,
}

impl Processfun{
    fn new() -> Processfun { 
        let input_buffer = IObuffer::new(0,0);
        let threadpool = threadpool::ThreadPool::new(0);
        Processfun {input_buffer, threadpool}
    }

    

}

#[derive(Debug, Clone, Default)]
struct IObuffer {
    slicesize: usize,
    slicenum: usize,
    data: Arc<Mutex<Vec<u8>>>,
    writepoint: Arc<Mutex<usize>>,
    writenum: Arc<Mutex<Wrapping<usize>>>,
    readnum: Arc<Mutex<Wrapping<usize>>>,
}

impl IObuffer{
    pub fn new(slicesize: usize, slicenum: usize) -> IObuffer {
        let buffersize = slicesize * slicenum;
        let data = Arc::new(Mutex::new(vec![0; buffersize]));
        let writepoint  = Arc::new(Mutex::new(0));
        let writenum = Arc::new(Mutex::new(Wrapping(0)));
        let readnum = Arc::new(Mutex::new(Wrapping(0)));

        IObuffer {slicesize, slicenum, data, writepoint, writenum, readnum}
    }

    pub fn buffersize(&self) -> usize {
        self.slicenum * self.slicesize
    }

    pub fn write(&mut self, uin: Vec<u8>) -> usize {
        let u_len = uin.len() / self.slicesize;
        let mut writenum = self.writenum.lock().unwrap();
        let readnum = self.readnum.lock().unwrap();
        let mut writepoint = self.writepoint.lock().unwrap();
        //let w1 = (*writenum + Wrapping(u_len) - *readnum).0;
        
        let w = cmp::min(self.slicenum - (*writenum - *readnum).0, u_len);

        if w > 0 {
            let mut data = self.data.lock().unwrap();
            if *writepoint + w <= self.slicenum {
                data[*writepoint..(*writepoint + w * self.slicesize)].copy_from_slice(&uin[0..w * self.slicesize]);
            } else {
                let w1 = self.slicenum - *writepoint;
                data[*writepoint..(self.slicenum * self.slicesize)].copy_from_slice(&uin[0..w1 * self.slicesize]);
                let w2 = w - w1;
                data[0..w2 * self.slicesize].copy_from_slice(&uin[w1 * self.slicesize..w * self.slicesize]);
            }
            *writepoint += w;
            if *writepoint >= self.slicenum {
                *writepoint -= self.slicenum;
            }
            *writenum += w;
        }
        w
    }
}