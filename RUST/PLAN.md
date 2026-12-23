# CTrecon in Rust — engineering plan

This note records the current MATLAB-to-Rust port of `CTrecon`, the work already started, the agreed design for the current implementation job (`nodepriostep` and `nodepoststep`), and the following job: offline `loadrawdata`. Rust `recon_access` dispatches pipeline nodes onto threads after the serial prefix `initial` -> `loadcorrs` -> `pipelineprepare`.

MATLAB remains the reference implementation. The Rust crate lives in `RUST/`. The current test benchmark is `data/recon_readraw_test1.json`.

## 1. Runtime path

Users run recon tasks from a command window.

```text
reconshell.rs  ->  reconprocess.rs  ->  recon_access.rs
                                         |
                                         v
                               MATLAB recon_access.m
```

| Role | Path |
|---|---|
| Command shell | `RUST/src/shell/reconshell.rs` |
| Recon worker | `RUST/src/recon/reconprocess.rs` |
| Rust recon governor | `RUST/src/recon/recon_access.rs` |
| MATLAB recon governor | `recon/recon_access.m` |

`reconshell.rs` owns the prompt, local commands (`cd`, monitor, `wait`, `quit`, scripts), and forwards recon commands to the worker. `reconprocess.rs` handles `loadprotocol`, `series`, `initial`, `rawdata`, `offset`, and `recon`. The `recon` command calls `recon_access`.

MATLAB `CTrecon.m` is the series loop around `recon_access`. In Rust, that series setup currently lives in `reconprocess.rs`.

MATLAB `recon_access.m` runs one node at a time. Rust is multi-thread: `initial`, `loadcorrs`, and `pipelineprepare` stay serial on the `recon_access` thread. Every later pipeline node can run in parallel, one node per thread. `recon_access` dispatches those node jobs and collects their completion.

## 2. Current Rust status

The crate compiles. `data/test.recon` runs `lp` + `initial` + `recon` on `data/recon_readraw_test1.json` through `reconinitial`, `loadcorrs`, and `pipelineprepare`.

Already started:

- recon shell, protocol load, series initial
- `recon_access` through `reconinitial`, `loadcorrs`, and `pipelineprepare`
- pipeline config, loop rename, `PipeLineParam`, `n32`, pool carry/circulate setup
- node stubs: `loadrawdata`, `log2`, `aircorr`, `referencecorr`, `donothing`, `pipelinestuck`
- known-size `.corr` unpack into `prmflow.corrtable` / `prmflow.system.detector`
- `Prmflow` uses `system.corrext`; `Protocol.seriesindex` loads from JSON with default `status.series_index`

`recon_readraw_test1` currently loads Air. Detector lands on `prmflow.system.detector`. `pipelinestuck` is registered, so default prepare runs for it. Rust `pipelinestuck` consumes incoming pool data and produces no output. This pipe has no `Offfocal` node.

Still open from load-cali:

- detector collimator exposure and `collimatedcorr` / `fixfocalnumber`
- Offfocal and the other correction nodes

Still open in `recon_access.rs`:

- dispatch of ready pipeline nodes, one node per thread
- pool recycle
- pipeline restart and destroy

`recon_access.rs` currently stops after pipeline prepare and prints debug state.

Current implementation job: `nodepriostep` and `nodepoststep`. Following job: offline `loadrawdata`, which reads a rawdata file from disk. In this job, `Log2`, `Air`, and `Reference` stay in do-nothing state. Algorithm codes for those nodes wait.

## 3. Current job: nodepriostep and nodepoststep

MATLAB pipeline nodes share one template. `reconnode_donothing.m` is the reference:

```text
nodepriostep  ->  kernel  ->  nodepoststep
```

`nodepriostep` reads the current and next pools, decides how many views to read/write, and for `kernellevel == 0` copies data forward. Rust keeps each pool buffer at the size set in `pipelineprepare`. `nodepoststep` then moves `ReadPoint`, `WritePoint`, and `AvailPoint`.

MATLAB files:

| Role | Path |
|---|---|
| Node prio step | `recon/pipelinelib/nodepriostep.m` |
| Node post step | `recon/pipelinelib/nodepoststep.m` |
| Pool prio step | `recon/pipelinelib/poolpriostep.m` |
| Pool resize (MATLAB only) | `recon/pipelinelib/poolresize.m` |
| Pool data copy | `recon/pipelinelib/pooldatacopy.m` |
| Move pool points | `recon/pipelinelib/movepointsaftercopy.m` |
| Template node | `recon/supportnodes/reconnode_donothing.m` |

### 3.1 `nodepriostep`

1. Set `status.currentjob.torunpoststep = true`.
2. If `pipeline.priostep` is false, set read/write counts to 0, `jobdone = 1`, and return.
3. Call `poolpriostep` on the current pool and next pool. Copy `jobdone` onto `status.jobdone`.
4. On error (`jobdone == 0`) or pass/stuck (`jobdone == 3` or `6`), set `topass` and return.
5. Resolve `nextnode` and `carrynode`. If the next pool is carried, the kernel writes into the owner pool.
6. If `kernellevel == 0` and the pool is not carried, copy `readnumber` views from the current pool to the carry pool.

MATLAB step 6 in `nodepriostep.m` calls `poolresize` so a pool buffer can grow or shrink at runtime. Rust rejects that flexibility. Pool size and buffer length stay as `pipelineprepare` left them. A write past the allocated pool is a stuck or overflow condition, handled by `poolpriostep` and the poststep overflow checks.

### 3.2 `nodepoststep`

1. Skip when `pipeline.poststep` is false or `torunpoststep` is false.
2. Clear `isshotstart` on the next pool after a shot start.
3. Move current `ReadPoint` / `ReadViewindex` by `readnumber`.
4. Move next `WritePoint` by `writenumber` and next `AvailPoint` by `newAvail`.
5. Check overflow on non-circulate pools (`errorcode` 310).
6. Branch input/output point moves (`errorcode` 311) wait until branch pools are opened.

## 4. Agreed Rust design

Keep MATLAB names and call order:

```text
RUST/src/recon/pipelinelib.rs
  nodepriostep
  nodepoststep
  poolpriostep
  pooldatacopy
  movepointsaftercopy
```

Each pipeline node later calls:

```text
nodepriostep -> kernel -> nodepoststep
```

`donothing` is the first node that should use this template.

In this job, `Log2`, `Air`, and `Reference` stay in do-nothing state. Each of those nodes uses the same prio/kernel/post template with an empty kernel. Log2, Air, and Reference algorithm codes wait.

`pipelinestuck` stays a Rust sink node. It consumes the current pool and produces no output. MATLAB `reconnode_pipelinestuck` / `reconnode_databuffer` stay unused for this node.

### 4.1 Pool keys

MATLAB binds each pool to the node that reads it:

```text
dataflow.pipepool.(nodename)     % pool read by nodename
```

Rust stores pools in a hashmap keyed by the writer and the reader:

```text
dataflow.pipepool: HashMap<(write node, read node), Vec<PipePool>>
```

This plan uses only the simple pool case. Every key is one of:

```text
(current node, next node)     % normal chain
(node, node)                  % first node: loadrawdata / readrawdata / readraw
```

Every `Vec<PipePool>` has length 1. Index 0 is the only pool.

The first-node pool is `PoolData::InputBuffer`: no head, `data: Vec<u8>` packed file bytes. The next pool after `loadrawdata` is `rawdata`.

`nodepriostep` / `nodepoststep` in Rust look up:

```text
current pool: pipepool[(prevnode, nodename)]     // (nodename, nodename) for the first node
next pool:    pipepool[(nodename, nextnode)]     // (nodename, nodename) if nextnode is NULL
```

### 4.2 Current job state

Expand `CurrentStatus` so it can hold the MATLAB `status.currentjob` fields used by these steps:

```text
pipeline_onoff
topass
torunpoststep
nextnode
carrynode
pipeline.readnumber
pipeline.writenumber
pipeline.newAvail
pipeline.Nexpand
pipeline.isshotstart
pipeline.Index_out
pipeline.jobdone
pipeline.errorcode
```

`recon_access` / `pipelineconsole` already understand `jobdone` 1..7. Priostep must set the same flags.

### 4.3 First engineering scope

Use the simple pool case only: keys `(current node, next node)` or `(node, node)` for the first node, `Vec` length 1, no branches. The current `recon_readraw_test1` pipeline is a single chain:

```text
loadrawdata -> Log2 -> Air -> Reference -> pipelinestuck
```

`pipelinestuck` is the last node. It reads `pipepool[(Reference, pipelinestuck)]`, consumes those views, and writes no next pool.

`Log2`, `Air`, and `Reference` stay in do-nothing state. They copy views forward with empty kernels.

Can wait:

- branch pools, extra `Vec` indices, and any `(write, read)` pair outside the simple case
- `pooltrace`
- GPU pool copy
- `kernellevel` 1 kernels that write the next pool themselves
- Log2, Air, and Reference algorithm codes

Pool index in Rust starts at 0. MATLAB pool points start at 1. Keep the Rust `PipePool` convention already used in `pipelineprepare`.

### 4.4 What the first prio/post port still needs

- `CurrentStatus` fields listed above
- `poolpriostep` for one current pool and one next pool: shot start, readable views, write space, stuck/pass flags
- `pooldatacopy` for `kernellevel == 0` into the buffers already allocated as `PoolData::Raw`
- `movepointsaftercopy` for `ReadPoint`, `WritePoint`, `AvailPoint`
- overflow checks on non-circulate pools

### 4.5 Parallel node dispatch

MATLAB `recon_access.m` runs one node at a time: `nodesentry`, then `pipelineconsol` / `rollpoling`.

Rust is multi-thread:

- `initial`, `loadcorrs`, and `pipelineprepare` stay serial on the `recon_access` thread.
- Every later pipeline node (`loadrawdata`, `Log2`, `Air`, `Reference`, `pipelinestuck`, and later nodes) can run in parallel.
- One node uses one thread.
- `recon_access` dispatches those node jobs and collects their completion.
- Any ready pipeline nodes may run together. Two nodes running at once is a typical case.

`StatusNode` already has `sleeping` and `running`. Pipe pools are already `Arc<Mutex<PipePool>>`, so two neighbor nodes can touch adjacent pools from two threads.

Max thread count is configurable, and CPU threads stay separate from GPU threads. Implementing those caps waits for a later job.

`recon_access.rs` currently stops after `pipelineprepare`. Implementation of the dispatcher waits until after prio/post and offline `loadrawdata`.

## 5. Following job: offline loadrawdata

After prio/post step, port [src/recon/nodes/loadrawdata.rs](D:\matlab\CTsimulation_github\RUST\src\recon\nodes\loadrawdata.rs) to match MATLAB in offline mode. Offline mode means `prmflow.protocol.rawdata` is a disk file. The node reads that file. Live / online IO stays out of this job.

MATLAB `nodesentry` maps `loadrawdata` / `readraw` to `recon/nodes/reconnode_readrawdata.m`:

| Role | Path |
|---|---|
| Raw reader node | `recon/nodes/reconnode_readrawdata.m` |
| File load | `recon/lib/loadrawdata.m` |
| Prepare | `recon/prepare/reconnode_loadrawdataprepare.m` |
| v2 unpack | `recon/external/raw2dataflowV2.m` |

Offline behavior:

- Empty `protocol.rawdata`: skip, `jobdone = 5`
- Missing file: error 101
- Read views from disk through `loadrawdata.m`
- `.raw` / `.bin`: `cfgmatchrule` + `sparsepack` using `prmflow.IOstandard`
- Benchmark file ends in `_v2.0.raw`, so unpack with `raw2dataflowV2.m`
- Prepare builds `prmflow.raw` (`startview`, `Nview`, `datablock`, `iblock`, `filereadpoint`)
- `kernellevel = 1`. After the file read, copy into the next pool, then `nodepoststep`
- More blocks left: `jobdone = 2`. Last block: `jobdone = 1`. Short read: error 106

Rust design for this job, still the simple pool case:

- First node pool: `pipepool[(nodename, nodename)]`, `PoolData::InputBuffer`, packed file bytes, `datasize = protocol.rawdatasize` (`57325` on `recon_readraw_test1`)
- Next pool after `loadrawdata`: `rawdata`
- `Vec<PipePool>` length 1, no branches

Offline read fills the first-node `InputBuffer` from the disk file. The `loadrawdata` kernel then unpacks those bytes into the next `rawdata` pool (`rawhead` + `rawdata`), matching MATLAB v2 field mapping.

`loadrawdata` is a dispatched pipeline node. It can run while the next node reads the pool `loadrawdata` just wrote.

`pipelinestuck` is also a dispatched pipeline node. It consumes the last pool and produces no output.

`Log2`, `Air`, and `Reference` stay in do-nothing state during this job. Data moves through those nodes with empty kernels. Algorithm codes wait.

Keep already recorded items: `poolresize` rejected, `recon_readraw_test1` benchmark, simple pool keys.

Work for this later job:

- `reconinitial.rs` currently loads `rawdata` from the protocol object. The test JSON puts `rawdata` on the recon object, same as MATLAB `prmflow.rawdata` copied onto `protocol.rawdata`.
- Protocol still lacks `viewnumber`, `shotnumber`, `viewperrot`, `rawdatastyle`, `startview`.
- `bindata.rs` already maps `.raw` to `rawdata_{version}` in `cfgmatchrule`. `loaddata` still handles `.corr` / `.json`.
- `RawHead` currently has `ReadingNumber` only.

Can wait:

- Online / live rawdata IO
- `fake` rawdata, `.mat` / `.pd` readers, circulate reading, pipeline restart, offset-file load
- Branch pools, `pooltrace`, GPU copy

## 6. Sample data

Use `D:\DigitalBay\WuYing\`.

```text
D:\DigitalBay\WuYing\
  IOstandard\                 binary layouts
  CT3.1\                      system, console rules, recon protocols, detector
  Data\20250306\cali\         .corr tables
```

`RUST/data/test.recon` loads `RUST/data/recon_readraw_test1.json`, which already points at these `D:\` paths. The check command is `test.recon`, or `lp data/recon_readraw_test1.json` then `initial` and `recon`. The JSON already names a disk rawdata path and `IOstandard`. Calibration files for this pipe stay in `Data\20250306\cali\`. Protocol `rawdatasize` is `57325`.

Cali tables:

| File | Notes |
|---|---|
| `Detector_v1.0.corr` | SID 526, SDD 960, 592 x 32 |
| `Air_160KV_32x1.5_0.41sec_CTxihu_v1.0.corr` | 160 KV, 32x1.5, 0.41 s |
| `Air_160KV_32x1.5_Infsec_CTxihu_v1.0.corr` | static / Inf speed |
| `Offfocal_160KV_32x1.5_CTxihu_v2.0.corr` | v2 |
| `Beamharden_160KV_32x1.5_CTxihu_v2.0.corr` | v2 |
| `Nonlinear_160KV_32x1.5_CTxihu_v1.0.corr` | present |
| `Crosstalk_160KV_32x1.5_CTxihu_v1.0.corr` | present |
| `Materialdecomp_160KV_CTxihu_v1.0.corr` | present |
| `MaterialdecompNearS_160KV_CTxihu_v1.0.corr` | present |

`CT3.1\detector\detector_v1.0.corr` has the same header geometry as the cali copy, but the bytes differ. MATLAB looks in `corrpath` first, so `recon_readraw_test1` should pick `Data\20250306\cali\Detector_v1.0.corr`. This pipe loads detector and Air.

## 7. Proposed implementation order

Current job, prio/post first:

1. Expand `CurrentStatus` with the prio/post job fields.
2. Port `poolpriostep` for `pipepool(1)`.
3. Port `pooldatacopy`.
4. Port `nodepriostep`.
5. Port `movepointsaftercopy` and `nodepoststep`.
6. Call the pair from `donothing` (or another registered stub) and print pool points after `recon` on `recon_readraw_test1.json`. Keep `Log2`, `Air`, and `Reference` in do-nothing state. When `pipelinestuck` runs, let it consume the current pool with no output.

First milestone target: one registered pipeline node can run prio step, skip the empty kernel, run post step, and leave updated pool points. `Log2`, `Air`, and `Reference` use that empty-kernel path.

Following job, offline `loadrawdata`:

7. Copy recon-level `rawdata` onto `protocol.rawdata`.
8. Extend protocol fields needed by prepare: `viewnumber`, `shotnumber`, `viewperrot`, `rawdatastyle`, `startview`.
9. Read the `.raw` file into the first-node `InputBuffer`.
10. Unpack v2 into the next `rawdata` pool.
11. Print views and pool points after `recon` on `recon_readraw_test1.json`. Keep `Log2`, `Air`, and `Reference` in do-nothing state.

After prio/post and offline `loadrawdata`, `recon_access` dispatches ready pipeline nodes in parallel, one node per thread.

## 8. Open choices

- Collimator slice-merge (`collimatorexposure`, `collimatedcorr`, `fixfocalnumber`) is still open from load-cali.
- `quickstart` currently sends `start`; the worker command is `recon`.
- Multi-thread dispatch of ready pipeline nodes, and pool recycle, follow after prio/post step.
- Offline `loadrawdata` follows prio/post step.
- Max thread count is configurable. CPU and GPU thread pools stay separate. Those caps wait for a later job.
- Rust `pipelinestuck` consumes incoming data and produces no output. MATLAB `reconnode_pipelinestuck` / `databuffer` stay unused.
- `Log2`, `Air`, and `Reference` stay in do-nothing state for this job. Algorithm codes for those nodes wait.
