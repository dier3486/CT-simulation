# CTrecon in Rust — engineering plan

This note records the current MATLAB-to-Rust port of `CTrecon`, the work already started, and the agreed design for the next job: load calibration tables.

MATLAB remains the reference implementation. The Rust crate lives in `RUST/` (`test2`).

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

## 2. Current Rust status

The crate compiles. Recent runs can load `data/recon_test2.json`, finish series initial, and reach `pipelineprepare`.

Already started:

- recon shell, protocol load, series initial
- `recon_access` through `reconinitial` and `pipelineprepare`
- pipeline config, loop rename, `PipeLineParam`, `n32`, pool carry/circulate setup
- node stubs: `loadrawdata`, `log2`, `aircorr`, `referencecorr`, `donothing`

Load calibration tables (`loadcorrs`) now runs: known-size `.corr` unpack into `prmflow.corrtable` / `prmflow.system.detector`. Collimator slice-merge is still open.

Still open in `recon_access.rs`:

- pipeline kick-off loop
- `nodesentry` / `rollpoling`
- pool recycle
- pipeline restart and destroy

`recon_access.rs` is still in progress. After initial it currently jumps to pipeline prepare and prints debug state.

## 3. Current job: load calibration tables

MATLAB does this in `recon/nodes/loadcalitables.m`, entered from `recon_access.m` as `loadcorrs`.

MATLAB steps:

1. Resolve `corrpath` and `corrext` (default `.corr`).
2. Find the detector table with `corrcouplerule`, else `detector_corr`.
3. Load the detector, then apply `collimatorexposure` and `detectorslicemerge`.
4. For each pipeline node, use `pipe.(node).corr` if set; otherwise match a file with `filematchrule`.
5. Load each table with `loaddata`, then `collimatedcorr` and `fixfocalnumber`.
6. Store results in `prmflow.corrtable.(nodename)` and `prmflow.system.detector`.

Missing files warn and continue. Some nodes have no calibration table. That is expected.

Nodes without a table include Log2, Reference, Rebin, Backprojection, and similar control/recon nodes. `log2_corr_v1.0.json` exists in the WuYing IOstandard folder, but the current cali folder has no Log2 `.corr`. Log2 stays without a table.

## 4. Agreed Rust design

Calibration file lookup uses `prmflow.system.corrext` (default `.corr`). The extension lives on `System` and is loaded from the system configure.

### 4.1 Table storage

Keep MATLAB’s placement:

```text
prmflow.corrtable.(node)
prmflow.system.detector
```

In Rust, each table is a `serde_json::Value` object, not a typed struct.

```text
prmflow.corrtable: Map<String, Value>
prmflow.corrtable["Air"]
prmflow.corrtable["Reference_00"]   // loop node, keyed by pipeline nodename
prmflow.system.detector
```

`loaddata` returns `Value`. Later prepare functions read fields such as `["main"]` and `["focalnumber"]` from that object. The current `CorrTable` enum in `nodes.rs` is not used for this step.

Binary arrays such as `main` and `position` become `Value::Array` of numbers. `serde_json` numbers are `f64` / `i64`; node math can convert to `f32` when the table is used.

### 4.2 Known-size `sparsepack`

A full clone of MATLAB `loadbindata` -> `sparsepack` is unnecessary for the engineering code.

MATLAB uses unknown `size` / `number` for rawdata and probes the first view. In the Rust engineering code, **size is always known**:

| File | `size` | `number` |
|---|---|---|
| `.corr` | file length | 1 |
| `.raw` | one view length from protocol and detector | views to read |

The Rust walker can be:

```text
sparsepack(bytes, bincfg, size, number, skip) -> Value
```

It should:

1. Take `size` and `number` as inputs.
2. Walk IOstandard fields in JSON order.
3. Evaluate expressions such as `$.Npixel*$.Nslice*3` or `$.RawDataSize/3`. Ignore MATLAB index forms such as `$(1)`: if the referenced value is a vector, use its first element. Arithmetic operators support integers and `n32` only. If an operand is not an integer / `n32`, log an error.
4. Use a running offset when `offset` is `null`.
5. Return one JSON object, or a list of objects when `number > 1`.

Leave out of the first engineering loader:

- unknown-size probing
- MATLAB `checksize` via first-view `sparsepack`
- file-handle dual path; read bytes instead

`.corr` loading and later rawdata loading can share this known-size `sparsepack`.

For the current WuYing helical protocol, rawdata is `24bit`, detector is `592 x 32`, and `rawdata_v1.0.json` has a 64-byte head:

```text
view size = 64 + 592 * 32 * 3 = 56896 bytes
```

Rawdata size is computed from detector `Npixel` / `Nslice` (or protocol collimator), `protocol.rawdatastyle`, and the IOstandard head layout. A mismatch with the file is a protocol/file error, not an unknown-size case.

### 4.3 What the first `.corr` loader still needs

- IOstandard JSON lookup by `cfgmatchrule` (`air_corr_v1.0.json`, `detector_corr_v1.0.json`, …)
- expression decode for `offset` / `number` / `size`, including `$.Field` and arithmetic such as `$.Npixel*$.Nslice*3`; ignore `(x)` and use the first vector element; operators accept integers and `n32` only, otherwise log an error
- field order: header integers before arrays that depend on them
- types used by the current tables: `Uint8`, `Int32`, `Single`, `Logical`
- sequential offsets for detector fields with `offset: null`

Can wait:

- `crossreferenceconfig` and `repeat` (`idealwater_corr_v2.x.json`)
- nested `Struct` fields
- `.mat`, `.ct`, XML IOstandard
- rawdata multi-view reading, until `loadrawdata` is ported

## 5. Sample data

Use `D:\DigitalBay\WuYing\`.

```text
D:\DigitalBay\WuYing\
  IOstandard\                 binary layouts
  CT3.1\                      system, console rules, recon protocols, detector
  Data\20250306\cali\         .corr tables
```

`RUST/data/recon_test2.json` already points at these `D:\` paths. There is no rawdata in this tree, only calibration files.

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

`CT3.1\detector\detector_v1.0.corr` has the same header geometry as the cali copy, but the bytes differ. MATLAB looks in `corrpath` first, so `recon_test2` should pick `Data\20250306\cali\Detector_v1.0.corr`.

Lookup rules in `CT3.1\console\filetagcouplerule.json` are simple: Air matches `KV` + `collimator`; Offfocal / Beamharden / Nonlinear / Crosstalk do the same; Materialdecomp matches `KV` only.

`collimatorexplain.json` defines `32x1.5` as 32 slices, merge scale 1. One field is spelled `endlsice`.

## 6. Proposed implementation order

1. Wire `recon_access`: after initial, call `loadcorrs`, then `pipelineconsole`. Copy `IOstandard` and `corrpath` onto `Prmflow` in `reconinitial`. File extension lookup uses `prmflow.system.corrext`.
2. Add known-size `sparsepack` and `.corr` `loaddata`, returning `Value`.
3. Load detector and Air first. Put them on `prmflow.system.detector` and `prmflow.corrtable["Air"]`.
4. Load the other present tables the same way: Offfocal, Crosstalk, Beamharden, Nonlinear, Materialdecomp.
5. Add detector collimator exposure and `collimatedcorr` / `fixfocalnumber`.
6. Check with `loadprotocol` + `initial` + `recon` on `recon_test2.json`. Later, compare with MATLAB `prmflow.corrtable`.

First milestone target: find and unpack detector + Air into `Value` objects. Collimator slice-merge can follow immediately after, because `airprepare` needs the merged table.

## 7. Open choices

- Collimator slice-merge (`collimatorexposure`, `collimatedcorr`, `fixfocalnumber`) is the next load-cali step.
- `quickstart` currently sends `start`; the worker command is `recon`.
