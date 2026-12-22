// use std::process::Command;
//use std::{process::Command, thread, time::Duration};
use std::sync::atomic::{AtomicU16, Ordering};
use std::thread::JoinHandle;
use std::{process::Command, sync::{Arc, Mutex, mpsc::{self, Sender, Receiver}}, thread, time::Duration};
// use std::rc::Rc;
// use std::cell::RefCell;
use std::fs::read_to_string;
use regex::Regex;

use crate::recon::{reconprocess::reconprocess, BitReg};

pub struct Shellconsol {
    current_dir: String,
    pub cmd_sender: Sender<String>,
    //cmd_receiver: Receiver<String>,
    pub process_status: BitReg,
    pub handle_reconprocess: Option<JoinHandle<()>>,
    logmonitor: Logmonitor,
    tickonprompt: u64,

}

impl Shellconsol {
    pub fn new(logfile: &str) -> Shellconsol {
        let current_dir = String::from(env!("CARGO_MANIFEST_DIR"));
        let (cmd_sender, cmd_receiver) = mpsc::channel();
        let process_status = BitReg::new();
        let logmonitor = Logmonitor::new(logfile.to_string());
        // recon process
        let process_status_c = process_status.clone();
        let handle = thread::spawn(move || {
            reconprocess(cmd_receiver, process_status_c);
        });
        let tickonprompt = 100;

        Shellconsol {current_dir, cmd_sender, process_status, 
            handle_reconprocess: Some(handle), logmonitor, tickonprompt}

        // let shellconsol = Rc::new(RefCell::new(Shellconsol 
        //     {current_dir, cmd_sender, process_status, handle_reconprocess: Some(handle), logmonitor, tickonprompt}));
        // shellconsol
    }

    pub fn as_mut(&mut self) -> &mut Shellconsol {
        self
    }

    // pub fn pstatus(&self) -> u16 {
    //     self.process_status.load()
    // }

    pub fn settickonpromot(&mut self, t: u64) {
        self.tickonprompt = t;
    }

    pub fn cmdprompt(&self) -> bool {
        thread::sleep(Duration::from_micros(self.tickonprompt));
        self.process_status.busyprompt()
        // let pstatus = self.pstatus();
        // pstatus != 1 && pstatus != 3
    }

    pub fn renew(&mut self) {
        if let Some(handle) = self.handle_reconprocess.take() {
            handle.join().unwrap();
        }
        let (cmd_sender, cmd_receiver) = mpsc::channel();
        let process_status_c = self.process_status.clone();
        let handle = thread::spawn(move || {
            reconprocess(cmd_receiver, process_status_c);
        });
        self.handle_reconprocess = Some(handle);
        self.cmd_sender = cmd_sender;
    }

    // use cmdexcute to call the private functions
    pub fn cmdexcute(&mut self, cmd: &String) -> bool {
        //let shellconsol = shellconsol_c.clone();
        let mut r = false;
        let cmd_split = shellwords::split(cmd.trim()).unwrap();
        if cmd_split.len() > 0 {
            match cmd_split[0].as_str() {
                // command cd
                //"cd" => cmd_current_dir = reconshell::mycd(cmd_current_dir.as_str(), cmd.as_str()),
                "cd" => self.mycd(cmd.to_string()),
                // start monitor
                "startmonitor" | "sm" => self.monitorstart(),
                // close monitor
                "closemonitor" | "cm" => self.monitorclose(),
                // sleep a while (the shell not the reconprocess)
                "shellsleep" => self.sleep(cmd_split),
                // wait until the reconprocess relexed
                "wait" => loop {
                    if !self.process_status.busyprompt() {break}
                }
                // quit (after join the reconprocess)
                "quit" | "q" => {
                    self.sendcmd("quit".to_string());
                    self.monitorclose();
                    self.pjoin();
                    r = true;
                }
                // forced quit (immediately)
                "quit!" | "q!" => {
                    self.sendcmd("quit".to_string());
                    self.monitorclose();
                    r = true;
                }
                // quick start
                "quickstart" | "qs" => {
                    self.monitorstart();
                    self.sendcmd("initial".to_string());
                    self.sendcmd("start".to_string());
                }
                // check the status of reconprocess
                "check" => println!("reconprocess: {}", self.process_status),
                // otherwise, send the command to reconprocess
                _ => self.sendcmd(cmd.to_string()),
                // NOTE: the commands in driving the reconprocess is somehow slow, 
                //       the fast/smart dispathes of the work threads are happening in the reconprocess.
            }
        }
        // return r
        r
    }

    // run cmd
    // call me like shellconsol.as_mut().command(cmd)
    pub fn command(&mut self, cmd: String) -> bool {
        let cmd = sparsecmd(&cmd);
        self.cmdrecurse(cmd)
    }

    // the private functions
    fn cmdtopowershell(&self, cmd: &str) -> bool {
        let re = Regex::new(r#"[ ]?^!(.+)"#).unwrap();
        let recmd = re.captures(cmd)
            .and_then(|caps| caps.get(1)) // 获取第一个捕获组
            .map(|m| m.as_str())          // 转换为 &str
            .unwrap_or("");           // None 时返回 ""
        if !recmd.is_empty() {
            let mut cmdout = Command::new("powershell")
                .arg("/C")
                .arg(&recmd)
                .current_dir(self.current_dir.as_str())
                .spawn()
                .expect("failed to execute process");
    
            let _ = cmdout.wait();
            true
        } else {
            false
        }
    }

    fn mycd(&mut self, cmd: String) {
        // command cd
        let cmdout = Command::new("powershell")
            .arg("/C")
            .arg(cmd.as_str())
            // add pwd after cd
            .arg(" ; pwd")
            .current_dir(self.current_dir.as_str())
            .output()
            .expect("failed to execute process");
        // the get the outputs of pwd
        let cmdout = String::from_utf8(cmdout.stdout).unwrap();
        // println!("{:?}", self.current_dir);
        // capture the new path
        let re = Regex::new(r#"(.+)\r?$"#).unwrap();
        let out_dir = re.captures(cmdout.trim())
            .and_then(|caps| caps.get(1)) // capture the first tag
            .map(|m| m.as_str())         // to &str
            .unwrap_or("");     // fill by "" while none
        println!("{}", out_dir);
        self.current_dir = out_dir.to_string();
    }

    fn pjoin(&mut self) {
        if let Some(handle) = self.handle_reconprocess.take() {
            handle.join().unwrap();
        }
    }

    fn monitorstart(&mut self) {
        self.logmonitor.start();
    }

    fn monitorclose(&mut self) {
        self.logmonitor.close();
    }

    fn sendcmd(&self, cmd: String) {
        self.cmd_sender.send(cmd).unwrap();
    }

    fn sleep(&self, cmd_split: Vec<String>) {
        tosleep(cmd_split);
    }

    fn cmdrecurse(&mut self, cmd: Vec<String>) -> bool {
        for c in cmd {
            if c.is_empty() {}
            else if self.cmdtopowershell(c.trim()) {}
            else if let Some(c_script) = cmdscript(&c) {
                self.cmdrecurse(c_script);
            } 
            else if self.cmdexcute(&c) {return true}
        }
        false
    }
}


fn tosleep(cmd_split: Vec<String>) {
    assert!(cmd_split.len() > 0);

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
    if t > 0 {
        let re = Regex::new(r#"^\d+([a-zA-Z]+)"#).unwrap();
        let Some(caps) = re.captures(cmd_split[1].as_str()) else {
            println!("sleeping {:?}ms...", t);
            thread::sleep(Duration::from_millis(t));
            return
        };

        // println!("caps: {:?}", caps);
        match &caps[1] {
            "ns" | "nanos" => {
                println!("sleeping {:?}ns...", t);
                thread::sleep(Duration::from_nanos(t));
            }
            "us" | "micros" => {
                println!("sleeping {:?}us...", t);
                thread::sleep(Duration::from_micros(t));
            }
            "ms" | "millis" => {
                println!("sleeping {:?}ms...", t);
                thread::sleep(Duration::from_millis(t));
            }
            "s" | "secs" => {
                println!("sleeping {:?}sec...", t);
                thread::sleep(Duration::from_secs(t));
            }
            _ => {
                println!("sleeping {:?}ms...", t);
                thread::sleep(Duration::from_millis(t));
            }
        }
    }
}

pub struct Logmonitor{
    pid: u32,
    logfile: String
}

impl Logmonitor{
    pub fn new(logfile :String) -> Logmonitor { 
        let pid = 0;
        Logmonitor {pid, logfile}
    }

    pub fn start(&mut self) {
        if self.pid != 0 {
            return
        }
        // call the command Get-Content in powershell as the logfile monitor
        let arg_str = format!("-PassThru -ArgumentList '-NoExit', 'Get-Content {} -Wait -Tail 30'", 
            self.logfile);
        let output = Command::new("powershell")
            .args(&["/C", "$a = Start-Process", "powershell"])
            .arg(arg_str)
            //.arg("-PassThru -ArgumentList '-NoExit', 'Get-Content ./logs/app.log -Wait -Tail 30'")
            .arg("; $a.ID")
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .output()
            .expect("failed to execute process");
        self.pid = str::from_utf8(&output.stdout).unwrap()
            .trim()
            .parse()
            .expect("Wanted a number");
    }

    pub fn close(&mut self) {
        if self.pid == 0 {
            return
        }
        // /F is required. 
        let cmd_content = format!("taskkill /F /PID {}", self.pid);
        let mut cmdkill = Command::new("cmd")
            .arg("/C")
            .arg(&cmd_content)
            .spawn()
            .expect("failed to execute process");

        let _ = cmdkill.wait();
        self.pid = 0;
    }
}

// pub function to sparse the command string to a vector of commands
fn sparsecmd(cmd: &String) -> Vec<String> {
    cmd.trim().split("\r\n").flat_map(|s| s.split(";")).map(|s| s.to_string()).collect()
}

// to parse a script file (in .recon or .sh) to a vector of commands
fn cmdscript(c: &String) -> Option<Vec<String>> {
    // the command script is a file in .recon or .sh
    let re = Regex::new(r#"(\.recon|\.sh)$"#).unwrap();
    let Some(_) = re.captures(c.trim())  else {
        return None
    };
    let r_str = read_to_string(c.trim()).unwrap();
    let r = sparsecmd(&r_str);
    Some(r)
}

