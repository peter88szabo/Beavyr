//! One JAX process per search. A line is one geometry (bohr) and the response
//! is its energy and complete gradient (Eh, Eh/bohr), tagged with the request ID.
use super::{job::JobType, method::MethodConfig};
use crate::qchem_interfaces::so3lr_run as so3lr;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::sync::Mutex;
use std::time::Duration;

pub(crate) struct Worker<'a> {
    requests: mpsc::Sender<String>,
    responses: mpsc::Receiver<String>,
    stderr: PathBuf,
    child: &'a Mutex<Option<Child>>,
}

impl<'a> Worker<'a> {
    pub(crate) fn calculator(
        dir: &Path,
        atoms: &[String],
        coords_bohr: &[f64],
        charge: i32,
        multiplicity: i32,
        config: &MethodConfig,
        child: &'a Mutex<Option<Child>>,
    ) -> anyhow::Result<Self> {
        use crate::forcefield::dreiding::objective::BOHR_TO_ANGSTROM;
        let coords: Vec<_> = coords_bohr.iter().map(|x| x * BOHR_TO_ANGSTROM).collect();
        let script = so3lr::script_text(
            JobType::Gradient,
            charge,
            multiplicity,
            config,
            atoms,
            &coords,
        )
        .map_err(anyhow::Error::msg)?;
        fs::create_dir_all(dir)?;
        Self::start(dir, &script, child)
    }

    fn start(dir: &Path, script: &str, child: &'a Mutex<Option<Child>>) -> anyhow::Result<Self> {
        so3lr::write_script(dir, script).map_err(anyhow::Error::msg)?;
        let stderr = dir.join("so3lr_worker.log");
        let (requests, input) = mpsc::channel::<String>();
        let (output, responses) = mpsc::channel();
        let mut slot = child
            .lock()
            .map_err(|_| anyhow::anyhow!("Cannot lock the SO3LR process"))?;
        anyhow::ensure!(slot.is_none(), "A calculation process is already running.");
        let mut process = so3lr::command(dir, true)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(fs::File::create(&stderr)?)
            .spawn()
            .map_err(|e| anyhow::anyhow!("Cannot start the SO3LR calculator: {e}"))?;
        let mut writer = process.stdin.take().unwrap();
        let reader = BufReader::new(process.stdout.take().unwrap());
        *slot = Some(process);
        drop(slot);
        let worker = Self {
            requests,
            responses,
            stderr,
            child,
        };
        // Neither a full pipe nor a long JAX compilation may prevent cancellation.
        // Dropping the worker shuts both channels and reaps the process.
        std::thread::Builder::new()
            .name("SO3LR I/O".into())
            .spawn(move || {
                let mut replies = reader
                    .lines()
                    .map_while(Result::ok)
                    .filter(|line| line.starts_with("BEAVYR "));
                for request in input {
                    if writer.write_all(request.as_bytes()).is_err() || writer.flush().is_err() {
                        break;
                    }
                    let Some(line) = replies.next() else { break };
                    if output.send(line).is_err() {
                        break;
                    }
                }
            })?;
        Ok(worker)
    }

    pub(crate) fn evaluate(
        &self,
        id: usize,
        x: &[f64],
        cancel: &AtomicBool,
    ) -> anyhow::Result<(f64, Vec<f64>)> {
        use std::fmt::Write as _;
        let mut row = id.to_string();
        for v in x {
            write!(&mut row, " {v}")?;
        }
        row.push('\n');
        self.requests
            .send(row)
            .map_err(|_| anyhow::anyhow!(so3lr::failure(&self.stderr)))?;
        loop {
            let reply = self.responses.recv_timeout(Duration::from_millis(50));
            anyhow::ensure!(!cancel.load(Ordering::SeqCst), "Cancelled.");
            match reply {
                Ok(line) => return parse(&line, id, x.len()),
                Err(RecvTimeoutError::Timeout) => continue,
                Err(RecvTimeoutError::Disconnected) => anyhow::bail!(so3lr::failure(&self.stderr)),
            }
        }
    }
}

fn parse(line: &str, id: usize, dimensions: usize) -> anyhow::Result<(f64, Vec<f64>)> {
    let mut fields = line.split_whitespace();
    anyhow::ensure!(
        fields.next() == Some("BEAVYR") && fields.next().and_then(|s| s.parse().ok()) == Some(id),
        "SO3LR returned a result for a different geometry."
    );
    let mut numbers = fields.map(str::parse::<f64>);
    let energy = numbers
        .next()
        .ok_or_else(|| anyhow::anyhow!("Missing SO3LR energy"))??;
    let gradient = numbers.collect::<Result<Vec<_>, _>>()?;
    anyhow::ensure!(
        energy.is_finite()
            && gradient.len() == dimensions
            && gradient.iter().all(|v| v.is_finite()),
        "SO3LR returned incomplete or non-finite data."
    );
    Ok((energy, gradient))
}

impl Drop for Worker<'_> {
    fn drop(&mut self) {
        let mut slot = self.child.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(mut process) = slot.take() {
            let _ = process.kill();
            let _ = process.wait();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qchem_interfaces::xtb_optimize::create_xtb_run_dir;
    use std::time::Instant;

    #[test]
    #[ignore = "requires a configured Python interpreter"]
    fn installed_cancel_while_waiting_reaps_the_worker() {
        let dir = create_xtb_run_dir(&std::env::temp_dir()).unwrap();
        let child = Mutex::new(None);
        let cancelled = AtomicBool::new(false);
        let script = "import time\ninput()\ntime.sleep(30)\n";
        let worker = Worker::start(&dir, script, &child).unwrap();
        let start = Instant::now();
        std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(Duration::from_millis(150));
                cancelled.store(true, Ordering::SeqCst);
            });
            let err = worker.evaluate(1, &[1., 2., 3.], &cancelled).unwrap_err();
            assert!(err.to_string().contains("Cancelled"));
        });
        drop(worker);
        assert!(child.lock().unwrap().is_none());
        assert!(start.elapsed() < Duration::from_secs(5));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn each_reply_must_match_one_geometry_and_contain_a_finite_gradient() {
        let line = "BEAVYR 7 -1.23 0 0 0.3";
        assert_eq!(parse(line, 7, 3).unwrap(), (-1.23, vec![0., 0., 0.3]));
        assert!(parse(line, 6, 3).is_err());
        assert!(parse(line, 7, 6).is_err());
        assert!(parse("BEAVYR 7 NaN 0 0 0", 7, 3).is_err());
        assert!(parse("BEAVYR 7 -1.23 NaN 0 0", 7, 3).is_err());
    }
}
