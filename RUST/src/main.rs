use std::io::{self, Write};
//use std::io::Write;
use std::error::Error;
use std::sync::atomic::{AtomicU16, Ordering};
use std::{process::Command, thread, time::Duration, sync::{Arc, Mutex, mpsc}};
// use std::collections::HashMap;
// use std::num::Wrapping;
use std::rc::Rc;
use std::cell::RefCell;
use std::fs::read_to_string;

use log4rs::config::{self, RawConfig};
// use regex::Regex;
// to use log4rs
use log::{error, info, trace};

// pub
pub mod shell;
use crate::shell::reconshell;
pub mod recon;
// use crate::recon::reconprocess::reconprocess;
pub mod IO;

// use crate::recon::pipelinelib;

macro_rules! LOG4RS_CFGFILE {
    () => (concat!(env!("CARGO_MANIFEST_DIR"), "\\", "log4rs.yaml"))
}
static LOGFILE : &str= "./logs/app.log";

fn main() {
    // employ log4rs
    let config_str = include_str!(LOG4RS_CFGFILE!());
    let config: RawConfig = serde_yaml::from_str(config_str).unwrap();
    log4rs::init_raw_config(config).unwrap();
    // log a hello world
    info!("Start from main.");

    // recon shell
    let _ = reconshell();

    // say byebye
    info!("End in main.");
}

/// the reconshell
fn reconshell() -> Result<(), Box<dyn Error>> {
    // the reconshell only have method new()
    println!("### Welcome to Recon-Shell ###");

    // start the shellconsol
    let mut shellconsol = reconshell::Shellconsol::new(LOGFILE);
    // let shellconsol_ref = &mut shellconsol.borrow_mut();

    // loop the cammand io
    loop {
        // check if the cammand prompt is available
        if shellconsol.cmdprompt() {continue}
        // if do,
        print!(">> ");
        io::stdout().flush().unwrap();
        // lessoning the command from io
        let mut cmd = String::new();
        io::stdin()
            .read_line(&mut cmd)
            .expect("Failed to read line");

        if shellconsol.as_mut().command(cmd) {break}
    }


    Ok(())
}