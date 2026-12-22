use log::{error, info, trace};
use std::{process::Command, sync::{Arc, Mutex, mpsc}, thread::{self, JoinHandle}, time::Duration};
use std::sync::atomic::{AtomicBool, Ordering};

type Job = Box<dyn FnOnce() + Send + 'static>;

#[derive(Debug, Default)]
struct Worker {
    id: usize,
    thread: Option<thread::JoinHandle<()>>,
    job_flag: Arc<AtomicBool>,
    //job_flag: bool,
}

impl Worker {
    fn new(id: usize, run_flag: Arc<AtomicBool>, receiver: Arc<Mutex<mpsc::Receiver<Job>>>) -> Worker {
        let run_flag_clone = run_flag.clone();
        let job_flag_thread = Arc::new(AtomicBool::new(false));
        let job_flag = job_flag_thread.clone();
        //let thread = thread::spawn(|| {});
        let thread = Some(thread::spawn(move || {
            loop {
                let job: Result<Box<dyn FnOnce() + Send>, mpsc::RecvError> = receiver.lock().unwrap().recv();
                match job {
                    Ok(job) => {
                        //println!("Worker {id} got a job; executing.");
                        info!("Worker {id} got a job in size {}; executing.", size_of_val(&job));
                        job_flag_thread.store(true, Ordering::Relaxed);
                        job();
                        job_flag_thread.store(false, Ordering::Relaxed);
                        let r1 = run_flag_clone.load(std::sync::atomic::Ordering::Relaxed);
                        //println!("job {r1}");
                        if !r1 {
                            break;
                        }
                    }
                    Err(_) => {
                        break;
                    }
                }
            }
        }));
        Worker { id, thread, job_flag}
    }
}

#[derive(Debug, Default)]
pub struct ThreadPool {
    workers: Vec<Worker>,
    //sender: mpsc::Sender<Job>,
    sender: Option<mpsc::SyncSender<Job>>,
    //receiver: Arc<Mutex>,
    run_flag: Arc<AtomicBool>,
}

impl ThreadPool{
    pub fn new(size: usize) -> ThreadPool {
        /* new ThreadPool */
        let (sender, receiver) = mpsc::sync_channel(size *2);
        let receiver = Arc::new(Mutex::new(receiver));
        let run_flag = Arc::new(AtomicBool::new(true));
        // let run_flag2 : [AtomicBool; 2] = array_init::array_init(|_| AtomicBool::new(true));
        // let run_flag2 = Arc::new(run_flag2);
        let mut workers = Vec::with_capacity(size);
        for id in 0..size {
            let run_flag_clone = run_flag.clone();
            workers.push(Worker::new(id, run_flag_clone, Arc::clone(&receiver)));
        }
        //let type1 = AtomicBool;
        //workers[0].thread.into();
        //let type1 = AtomicBool;
        //let mut run_flag = true;
        ThreadPool {workers, sender:Some(sender), run_flag}
    }

    pub fn execute<F>(&self, f: F) -> bool
    where
        F: FnOnce() + Send + 'static,
    {
        /* to execute a job */
        //assert!(!self.workers.is_empty());
        if self.workers.is_empty() {
            true
        } else {
            let job = Box::new(f);
            self.sender.as_ref().unwrap().send(job).unwrap();
            false
        }
    }

    pub fn stop(& mut self){
        /* clear all wokers */
        // set the run_flag to false
        self.run_flag.store(false, Ordering::Relaxed);
        // drop the sender
        self.drop();
        // wait
        self.join();
        // Clear the workers
        let _ = &self.workers.clear();
        //let _ = &self.sender;
    }

    pub fn renew(& mut self, size: usize) -> bool {
        assert!(size > 0);

        if self.workers.is_empty() {
            self.run_flag.store(true, Ordering::Relaxed);
            let (sender, receiver) = mpsc::sync_channel(size * 2);
            let receiver = Arc::new(Mutex::new(receiver));
            
            self.sender = Some(sender);
            for id in 0..size {
                let run_flag_clone = self.run_flag.clone();
                self.workers.push(Worker::new(id, run_flag_clone, Arc::clone(&receiver)));
            }
            false
        } else {
            true
        }
    }

    pub fn workerstatus(&self) {
        for iw in 0..self.workers.len() {
            let job_flag_clone = self.workers[iw].job_flag.clone();
            let jon_run = job_flag_clone.load(std::sync::atomic::Ordering::Relaxed);
            let id = self.workers[iw].id;
            println!("Worker[{id}] in job run: {jon_run}");
        }

    }

    pub fn drop(& mut self) {
        drop(self.sender.take());
    }

    pub fn join(& mut self) {
        for iw in 0..self.workers.len() {
            self.workers[iw].thread.take().map(|x| x.join().unwrap());
        }
    }

}