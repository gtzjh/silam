# 巴伐利亚桦树花粉再分析运行手册

用 SILAM v5.9.1 分别运行 2020、2021 年的 EXP1 基线、EXP2 年度反演及回放、EXP3 联合校正正演。用固定留出站评价三组结果。本文给出运行接口和通过条件，命令及阈值还需在目标容器实测。若检出的版本仍带旧控制模板，或表中脚本、验收入口尚未就绪，将相应步骤记为 `BLOCKED`。

## 本地工作区交接

A1 创建前须有干净的 `main` 基准，两篇参考论文及其配图已进入该基准。用支持 `worktree list --porcelain -z` 的 Git 核对登记。旧 Git 无法读取 NUL 分隔记录、基准未准备好或存在工作区冲突时，暂停创建。实验修改只在已核验的任务工作区进行，`main` 作为来源，保留 `v5.9.1` 官方备份。

以下为只读核对命令，将 `LOCAL_REPO` 和 `LOCAL_WORKTREE` 分别设为主工作区及任务工作区路径。将 `BASE_SHA`、`BRANCH` 设为创建时记录的基准 SHA 和任务分支。

```bash
set -euo pipefail
case "$BRANCH" in main|v5.9.1) exit 1 ;; esac
git -C "$LOCAL_REPO" worktree list --porcelain -z |
  while IFS= read -r -d '' field; do printf '%q\n' "$field"; done
git -C "$LOCAL_REPO" --no-optional-locks status --porcelain=v1 --untracked-files=all --ignore-submodules=none
git -C "$LOCAL_WORKTREE" --no-optional-locks status --porcelain=v1 --untracked-files=all --ignore-submodules=none
main_common="$(git -C "$LOCAL_REPO" rev-parse --path-format=absolute --git-common-dir)"
task_common="$(git -C "$LOCAL_WORKTREE" rev-parse --path-format=absolute --git-common-dir)"
test "$main_common" = "$task_common"
test "$(git -C "$LOCAL_WORKTREE" symbolic-ref --short HEAD)" = "$BRANCH"
git -C "$LOCAL_WORKTREE" merge-base --is-ancestor "$BASE_SHA" HEAD
test "$(readlink "$LOCAL_WORKTREE/.tmp")" = ../../.tmp
```

将登记路径和实际 checkout 对照，确认相对链接指向主目录的 `.tmp`。新建时两个目录的状态均须干净，任务 `HEAD` 等于基准。复用时检查祖先关系并记录现况。交接包含 `worktree_path`、`branch`、`base_commit`、`head` 和 `clean`。

日常开发及提交检查在宿主机的任务工作区根目录执行。首次用 `conda env create -f environment.yml` 创建 `silam`。已有环境时按 [environment.yml](../environment.yml) 核对依赖。新增或修改 Python 文件后，将本次改动的相对路径放入 Bash 数组 `changed_files`，激活环境并执行提交检查。

```bash
conda activate silam
pre-commit run --files "${changed_files[@]}"
```

## 1. 远端环境与点源检查

本地使用已核验的任务工作区准备代码和静态检查。真实数据处理、编译和模拟在约定服务器的现有容器内完成。本地根据私下交接设置连接变量。

```bash
ssh -p "${SILAM_SSH_PORT:?}" "${SILAM_SSH_TARGET:?}"
```

以下使用 Bash。进入容器后，将 `P` 设为获准使用的项目父目录，`IMG` 设为只读分类影像目录。两者均为绝对路径。从代码交接取得公开 GitHub 仓库地址 `REPO_URL`、任务分支 `BRANCH` 和预期完整 `CODE_SHA`。同一次运行的协作者使用同一 `RUN_ID`。

```bash
set -euo pipefail
umask 077
export P="${P:?}" IMG="${IMG:?}"
export REPO_URL="${REPO_URL:?}" BRANCH="${BRANCH:?}" CODE_SHA="${CODE_SHA:?}"
case "$BRANCH" in main|v5.9.1) exit 1 ;; esac
export S="$P/silam" D="$P/silam-data"
export BIN="$S/bin/bavaria.gnu"
export PYTHON_BIN_DIR="${PYTHON_BIN_DIR:-$D/runtime/python/bin}"
export GNU_TIME="${GNU_TIME:-$D/runtime/gnu-time/bin/time}"
df -h "$P"
if ! quota -s; then printf '%s\n' '个人存储配额未知' >&2; fi
cat /proc/self/cgroup
```

按容器的 cgroup 挂载点核对 CPU 配额和内存上限，例如 cgroup v2 的 `cpu.max`、`cpuset.cpus.effective`、`memory.max`。个人存储配额查不到时记录为未知，继续执行。`df` 只提供共享文件系统剩余空间。核对 `P` 和 `D` 的写权限以及 `IMG` 的读权限。将私有工具和 Python 环境、原始输入、缓存、先导及运行结果放入 `D`，确认其物理路径在 `S` 外且目录权限适合受限数据。遇实际空间不足或读写失败时暂停受影响步骤。

仅在 `S` 路径未占用时从 `P` 克隆。已有 `S` 时，先核对 `origin` 是交接中的仓库、分支名匹配且工作区干净。然后获取该任务分支并给预期提交做快进。根据 `S` 是否已存在选择以下一段命令。

```bash
cd "$P"
test ! -e "$S"
test ! -L "$S"
git clone --single-branch --branch "$BRANCH" -- "$REPO_URL" "$S"
```

```bash
cd "$S"
test "$(git remote get-url origin)" = "$REPO_URL"
test "$(git symbolic-ref --short HEAD)" = "$BRANCH"
checkout_status="$(git --no-optional-locks status --porcelain=v1 --untracked-files=all)"
test -z "$checkout_status"
git fetch origin "$BRANCH"
test "$(git rev-parse FETCH_HEAD)" = "$CODE_SHA"
git merge --ff-only "$CODE_SHA"
```

克隆或快进后执行同一版本检查。Git 超时时，可把 GitHub 上指定 SHA 的归档解到另一新空目录，只做只读版本核对，记录归档来源和 SHA256。构建验收须等 Git 工作区与预期 SHA 对齐。保持现有 checkout 和运行目录供排查。

```bash
cd "$S"
test "$(git symbolic-ref --short HEAD)" = "$BRANCH"
test "$(git rev-parse HEAD)" = "$CODE_SHA"
checkout_status="$(git --no-optional-locks status --porcelain=v1 --untracked-files=all)"
test -z "$checkout_status"
```

确认 GNU make、gfortran/OpenMP、Perl、ecCodes（含样例和 `grib_api.mod`）、NetCDF-C/Fortran（含 `netcdf.mod`、`ncdump`）、BLAS/LAPACK、PROJ、bzip2、`envsubst`、`taskset` 和 GNU time 可用。按 `build/options.gnu` 核对编译器可见的 Fortran 模块及链接库。用 `gfortran --version`、`make --version`、`codes_info`、`nc-config --version`、`nf-config --version` 和 `"$GNU_TIME" --version` 记录环境。依赖缺失时在现有容器内补齐后重新检查。

在容器内复用已核验的私有 Python 环境和 GNU time。`PYTHON_BIN_DIR` 和 `GNU_TIME` 可由运行者指定为该环境的绝对路径。依赖包括 NumPy、pandas、xarray、netCDF4、SciPy、Rasterio、Shapely、pyproj、GeoPandas、Zarr v2 读取器和带 Blosc 的 numcodecs，以及预处理使用的 ecCodes Python 绑定。记录 `python --version`、`python -B -m pip freeze` 和 GRIB 工具所用的 ecCodes 版本。后续所有 `python` 命令在 `S` 根用同一解释器执行，保留断言。

```bash
mkdir -p "$D/raw" "$D/inputs" "$D/pilot" "$D/cache" "$D/runs"
test -x "$PYTHON_BIN_DIR/python"
test -x "$GNU_TIME"
export PATH="$PYTHON_BIN_DIR:$PATH"
unset PYTHONOPTIMIZE
test "$(command -v python)" = "$PYTHON_BIN_DIR/python"
```

### 服务器 CPU 上限

本任务在服务器上最多使用 **65 个逻辑 CPU**。从获准的私下交接读取 `SILAM_CPUSET`，填写本任务共用的 CPU 列表，支持逗号和闭区间。预处理、编译、运行和验收均在核实后的同一个 `taskset` 集合或其子集内执行。由执行者汇总同时运行的 OpenMP 线程、构建并发和 Python 工作进程等预算，合计不超过实际获准的 CPU 数及 65 的上限，并遵守容器 CPU 和内存限额。亲和性设置仅应用于任务专用 Bash 会话及其子进程，保留系统 cgroup 和其他任务的设置。

在启动任何任务前，从已配置私有 Python 的专用 Bash 执行以下检查。短测的 OpenMP 配额为 4，OpenBLAS、BLIS、MKL 和 NumExpr 均限 1。正式运行若调整 OpenMP 线程数，同时调整 `OMP_NUM_THREADS` 和 `OMP_THREAD_LIMIT`，并复核合计预算。

```bash
export SILAM_CPUSET="${SILAM_CPUSET:?请从私下交接读取获准的 CPU 列表}"
python -B - "$SILAM_CPUSET" <<'PY' || exit 1
import os
import sys

requested = set()
for entry in sys.argv[1].split(","):
    first, separator, last = entry.partition("-")
    lower = int(first)
    upper = int(last) if separator else lower
    if not 0 <= lower <= upper or upper - lower >= 65:
        raise SystemExit("CPU 列表含无效区间，或单个区间超过 65 个 CPU")
    requested.update(range(lower, upper + 1))
if not 1 <= len(requested) <= 65 or not requested <= os.sched_getaffinity(0):
    raise SystemExit("CPU 列表须含 1–65 个当前会话可用的逻辑 CPU")
PY
taskset -pc "$SILAM_CPUSET" "$BASHPID" || exit 1
taskset -pc "$BASHPID"
unset GOMP_CPU_AFFINITY OMP_PLACES
export OMP_PROC_BIND=false OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
export OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1
"$GNU_TIME" --version
python -B -m pip check
python -B -c 'import eccodes, geopandas, netCDF4, numcodecs, numpy, pandas, pyproj, rasterio, scipy, shapely, xarray, zarr'
```

每个执行会话均先按交接核实自己的有效集合，从该会话启动命令。保留 `taskset -pc` 读到的实际亲和性与并发预算。在运行期间可对本任务的进程读取实际亲和性复核。

由一位执行者创建 `R`，其他执行者直接加载已登记的 `RUN_ID` 和 `R`。`date` 仅用于新一轮。若 `mkdir "$R"` 发现冲突，先确认是否为同一轮交接，另一次运行使用新 `RUN_ID`。同一个 `S` 中串行构建。

```bash
export RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)"
export R="$D/runs/$RUN_ID"
mkdir "$R"
mkdir "$R/2020" "$R/2021" "$R/checks"
taskset -pc "$BASHPID" > "$R/cpu-affinity.txt"
cd "$S"
"$GNU_TIME" -v -o "$R/build-resources.log" \
  make -C build SETUP=gnu BRANCH=bavaria RULES=full -j2 > "$R/build.log" 2>&1
test -x "$BIN"
ldd "$BIN" > "$R/linkage.txt"
if grep -Fq 'not found' "$R/linkage.txt"; then
  exit 1
else
  test "$?" -eq 1
fi
sha256sum "$BIN" > "$R/binary.sha256"
git diff --exit-code HEAD --
```

A2 点源检查沿用 [CI 的复制布局](../.github/scripts/test-toypoint.sh)，从 `S` 复制算例到全新 `R/toy`，只在副本中设置 `ini` 链接。样例有自带气象输入。在 `toy` 中用编译好的串行程序运行。

```bash
cd "$S"
mkdir "$R/toy"
cp -a "$S/silam-toypoint/." "$R/toy/"
ln -sfn "$S/ini" "$R/toy/ini"
mkdir "$R/toy/output"
(
  cd "$R/toy"
  taskset -pc "$BASHPID" > cpu-affinity.txt
  "$GNU_TIME" -v "$BIN" toypoint_mpi.control > run.log 2> resources.log
)
grep -F 'Serial version' "$R/toy/run.log"
grep -F 'Finalising files after time loop' "$R/toy/run.log"
grep -F 'Final output after-step' "$R/toy/run.log"
test -s "$R/toy/output/toypoint.nc"
ncdump -v time "$R/toy/output/toypoint.nc" > "$R/toy/time.cdl"
```

比对 [CI 时间基准](../.github/scripts/toypoint-time.txt)，并读取有效浓度数据。以下检查约定 2017-01-01 06–12Z 共 7 帧，且点源的被动示踪物浓度在排除掩膜和填充值后有限并至少有一个正值。

```bash
python -B - "$R/toy/output/toypoint.nc" <<'PY'
import sys

import numpy as np
from netCDF4 import Dataset

with Dataset(sys.argv[1]) as dataset:
    time = dataset.variables["time"]
    assert time.units == "seconds since 2017-01-01 06:00:00 UTC", time.units
    values = time[:]
    assert not np.ma.getmaskarray(values).any(), values
    assert np.array_equal(values, np.arange(7) * 3600), values
    fields = [
        var for name, var in dataset.variables.items()
        if name.lower().startswith("cnc_")
        and "passive" in f"{name} {getattr(var, 'long_name', '')}".lower()
    ]
    assert fields, "Missing passive tracer concentration"
    for field in fields:
        values = np.ma.asarray(field[:]).compressed()
        assert values.size and np.isfinite(values).all(), field.name
        assert np.any(values > 0), field.name
PY
git diff --exit-code HEAD --
```

## 2. 输入和八个 CLI

从 `S` 运行下表命令。`Y` 逐年设为 `2020` 或 `2021`，`E` 设为 `EXP1`、`EXP2` 或 `EXP3`。先导时使用 `Y=2020 MODE=pilot`，通过试取及实际读入后逐年使用 `MODE=season`。表中括号内的验收编号用于后文的检查入口。

| CLI | 输入、用法及落盘 |
| --- | --- |
| `python -B preprocessing/01_prepare_era5.py --year "$Y" --mode "$MODE" --root "$D"` | 匿名读取 Google ARCO 原生模式层与地面 Zarr。产出 `$D/pilot/era5/$Y/` 或 `$D/inputs/era5/$Y/` 下每时次一对 `.ml`、`.sfc` 及 `manifest.json`。（A3、A4） |
| `python -B preprocessing/02_prepare_physiography.py --raw "$D/raw" --root "$D"` | ARCO 地表量、2019 C4、2020 灌溉和官方州界。产出 `$D/inputs/static/` 的 `phys.sfc`、`c4_frac.nc`、`irrigated_area.nc`、`bayern.gpkg` 及 `manifest.json`。（A5） |
| `python -B preprocessing/03_prepare_birch_map.py --year "$Y" --images "$IMG" --root "$D"` | 只读当年 10 m 分类瓦片、年度足迹索引、掩膜说明和已验收州界。产出 `$D/inputs/birch/$Y/` 的 `mask.nc` 和 `tiles.csv`。（A6） |
| `python -B preprocessing/04_prepare_observations.py --year "$Y" --raw "$D/raw/ePIN" --out "$R/$Y/obs"` | 原始站表和桦树日记录。写 `stations.prn`、`daily.csv`、`pairs.csv`、`eval.ts`。同年 EXP1 验收后对同一目录追加 `--reference "$R/$Y/EXP1/hourly"` 再执行，增加 `assim.ts` 和 `selection.csv`。（A7、A8、A12） |
| `python -B postprocessing/05_calculate_spin.py --case "$R/$Y/$E" --obs "$R/$Y/obs/daily.csv"` | 已验收的逐小时模拟与逐日观测。各算例写 `near_surface.nc`、`daily_pairs.csv`、`station_spin.csv`、`spin.nc`。（A14） |
| `python -B postprocessing/06_calculate_bias_map.py --runs "$R" --static "$D/inputs/static"` | 两年 EXP2 的 `station_spin.csv`、站点表和静态输入。写 `$R/calibration/station_ratios.csv` 和 `bias_ratio.nc`。（A15） |
| `python -B postprocessing/07_merge_corrections.py --analysis-dir "$R/$Y/EXP2/iteration" --ratio "$R/calibration/bias_ratio.nc" --year "$Y" --out "$R/$Y"` | 唯一选中的当年分析 GrADS（含控制及二进制文件）和共用偏差比。写当年 `annual_scale.nc` 和 `final_corr.nc`。（A16） |
| `python -B evaluation/08_evaluate.py --runs "$R" --out "$R/evaluation"` | 六算例、三阶段站点和网格积分、收支及追溯记录。写 `metrics.csv`、`emission_maps.nc`、`balance.csv`、`manifest.json`、`summary.md`。（A17） |

- **ERA5** 读取 0.25° 的 29×21 个格心，经度 8–15°E、纬度 46.5–51.5°N，含端点。使用 ARCO `ar/` 下的 `model-level-1h-0p25deg.zarr-v1` 和 `full_37-1h-0p25deg-chunk-1.zarr-v3`。模式层为 61–137，变量为 `u v t q clwc ciwc`，用全套 L137 A/B 半层系数。地面量为 `sp 2t 2d 10u 10v lsp cp tcc fsr sd swvl1 lai_hv lai_lv`。两种降水的独立小时积累量用 m 编码，参考时为有效时减一小时，`stepType=accum`、`startStep=0`、`endStep=1`。核对有效时、层号和纬度扫描。试取 2020-03-01 连续 24 小时与插值端点，记录真实流量、峰值占用、耗时和同块重读校验和。用分块字节范围和 Blosc 子块解码后即时裁切。先导值对不上、实际流量不可控或存储空间实际不足时停止扩取。通过 A4、A9 及资源评估后再取两年各 `[02-27 00Z, 07-04 00Z)` 和所需额外插值时次，同一有效时的气象只存一份。以匿名方式访问公开 ARCO 桶。合成夹具可用 `ARCO_ROOT` 指向本地同名 Zarr 根。
- **地表** `phys.sfc` 含地表位势、陆海掩膜、高低植被比例 `z lsm cvh cvl`。两比例场用气象网格和单时次，核对单位与覆盖。州界用官方州级几何，验证投影 EPSG:3035、有效面及所选行政代码。按 CLI 将原始州界放在 `$D/raw/physiography/`，使用 `alkis-verwaltung.zip` 或已核验的 BKG `VG250_LAN.shp`、配套文件和 `VG250_LAN.source.json`。缺少合规版本、来源或单位证据时暂停。两比例场的有效源覆盖见 `valid_fraction` 和静态清单。[C4 v2.2](https://zenodo.org/records/10516423) · [ECIRAv2](https://zenodo.org/records/15569388) · [巴伐利亚官方行政区数据](https://geodaten.bayern.de/opengeodata/index.html)
  - **A5 的 C4 输入** 必须在 `$D/raw/physiography/` 放置 `C4_distribution_NUS_v2.2.nc`，并核对 Zenodo 公布的 MD5。取经纬网格上 `C4_area` 的 2019 年切片，按文件全局属性声明的百分比换算为 0–1 的覆盖率。[C4 v2.2 数据记录](https://zenodo.org/records/10516423)
  - **A5 的灌溉输入** 直接读取 `$D/raw/physiography/Total_IR_A_2020.tif`，核对来源及 SHA256。按气象格与有效源像元的重叠面积累计灌溉贡献，再除以整气象格面积。未覆盖部分的源贡献为零，可直接写出结果。[ECIRAv2 数据记录](https://doi.org/10.5281/zenodo.15569388)
- **桦树源** 核对 `$P/mapping/LargeImages/analysis/tile_label_counts_${Y}.shp` 与当年影像版本、实际 CRS、10 m 像元和有效范围。只取第 6 波段类别 2，沿 UTM 所属带去重。`birch_fraction` 为州内桦树相交面积除以整格面积，`state_fraction` 为州界所占份额。州外源为零，保留州界相交格。区分真实背景、已知非森林掩膜及未知 NoData。已有瓦片内的少量未知缺测不计入类别 2 面积，在 `tiles.csv` 逐瓦片记录缺测面积，在 `mask.nc` 记录全州年度缺测面积和占比。保持整格面积为分母。逐年核对格点面积积分与已知且去重的类别 2 输入面积，差异须 ≤0.1%。缺失瓦片、瓦片足迹未覆盖应有的州内范围、同优先级影像冲突、错年或面积误差超限时暂停。
- **ePIN** 仅将授权的 `loc.csv`、`spider_data.zip` 和所需 `concat_data/` 桦树日记录传至 `$D/raw/ePIN`，核对复制前后哈希。以原始 `from/to` 与站号核对合并表，站值单位为粒/m³，真实零值有效，空或负值缺测。固定留出 `DEBAMB`、`DEMIND`，其余十个候选站包含 `DEUFS`。从 3 月 10 日本地日锚定 56 组非重叠两日窗，跳过缺日、不连续和含夏令时交叠日的整对，保留 6 月 30 日供逐日评价。PRN 按 `station = ID lat lon 0 ID`，TS 按 UTC 结束时写为 `ID POLLEN_BIRCH YYYY M D H 48 value 6`。用原始日数和相同两日窗的 EXP1 第一层均值筛选，条件为有效日 ≥30、非零日 ≥5、Pearson r >0.3。资格表记录样本量、r 和排除原因。留出站只参与独立评价，空同化组当年停止反演。

示例取先导首时次的地表 GRIB 和静态产物核验键值、单位与维度。

```bash
grib_ls -p shortName,paramId,typeOfLevel,level,stepType,startStep,endStep,validityDate,validityTime \
  "$D/pilot/era5/2020/2020030100.sfc"
grib_ls "$D/inputs/static/phys.sfc"
ncdump -h "$D/inputs/static/c4_frac.nc"
ncdump -h "$D/inputs/static/irrigated_area.nc"
```

## 3. 渲染与运行

正式算例使用 EPSG:4326 的完整矩形域，外边界为 8.5–14.5°E、47–51°N，120×80 格，步长 0.05°。纬向格心 47.025–50.975°N，经向 8.525–14.475°E。源图、年度倍率和偏差图共用格心。模型读取的比例数组为 `(time=1,lat=80,lon=120)`，UTC、坐标单位为度、比例单位为 1，按年用 float32 落盘。计算积分与比值用 float64。先统一降序坐标，遇半格偏移、错年或错物种即停。

六个贴地层厚依次为 50、100、400、1000、2000、3000 m。保留完整矩形的输送、混合、重力沉降和干湿沉降，州界只约束排放并用于展示。保持 WES2013、KS2011_TF、2018_SCAVENGING、FULL_PARAM、DYNAMIC2。侧边来流为零。六层域顶为 6550 m，`hardtop` 在域顶标准气压高于 2000 Pa 时会拒绝初始化。设 `wind_diagnostics = topdown`，从顶面零空气质量通量出发，由上向下计算垂直质量通量，并沿用水平风。`hardtop` 另用泊松方程订正水平风。新配置须在有源短测中实测并确认顶面花粉净通量为零，再核验全域粒数收支。根据 2 m 日均温从 3 月 1 日开始积温，基温 3.5 °C，起止阈值为 87、169 °C·day。树冠年产粉量 10⁸ 粒/m²，桦树粒径 22 μm、密度 800 kg/m³，释放高度 1–50 m。

全程为 `[03-01 00Z, 07-01 00Z)`，无初始花粉，15 min 积分步长须经短例核定。每年每组设定 `Y` 和 `E`，确认对应门槛后，从 `S` 渲染到尚未创建的 `C`。短测在 `$R/checks/<验收编号>/<场景>` 中按相同方式渲染。先导气象短测仅将气象根换为 pilot，并将结束设为 03-02 00Z。以下为正式算例的渲染示例，重复执行时先设置需要的 `Y`、`E`。

```bash
cd "$S"
export Y=2020 E=EXP1
test "$(git rev-parse HEAD)" = "$CODE_SHA"
git diff --exit-code HEAD --
sha256sum -c "$R/binary.sha256"
case "$Y" in 2020|2021) ;; *) exit 1 ;; esac
case "$E" in EXP1|EXP2|EXP3) ;; *) exit 1 ;; esac
export C="$R/$Y/$E"
export DOY=60
if test "$Y" = 2020; then export DOY=61; fi
export CORR="TEST_FIELD pollen_corr_POLLEN_BIRCH_m22 SURFACE_LEVEL 1.0"
CTRL=ini/DA_ref.ctrl
if test "$E" = EXP2; then CTRL=ini/DA_iter_birch.ctrl; fi
if test "$E" = EXP3; then export CORR="NETCDF:birch_corr $R/$Y/final_corr.nc"; fi
mkdir "$C" || exit 1
mkdir "$C/hourly" "$C/iteration" || exit 1
envsubst '$Y $D $R $S $C $DOY $CORR' < ini/src_pollen_birch.ini > "$C/source.ini"
envsubst '$Y $E $D $R $S $C' < "$CTRL" > "$C/case.ctrl"
if grep -En '[$]([A-Za-z_]|\{)|(^|[[:space:]])[A-Za-z]:[\\/]' "$C/case.ctrl" "$C/source.ini"; then
  exit 1
else
  test "$?" -eq 1
fi
```

逐项核对渲染件中的空路径、必需键和引用文件的读权限，尤其是静态场、当年掩膜、小时气象、标准表及输出清单。SILAM 原生 `%y4%m2%d2%h2` 保留到运行时。EXP2 需核对同化及评价 TS、站表和 `$S/ini/cov_birch.ini`。EXP3 需核对唯一 `pollen_corr` 场及其年份。核对专用 NetCDF 映射，`birch_mask` 读 `birch_fraction`，`birch_corr` 读 `pollen_corr`。模板必须经过对应验收才能运行。启动前再次确认 SHA、跟踪文件和二进制哈希。通过原子创建 `.run-started` 占用算例目录，发现已有标记或日志就停止并保留现场。在 `C` 归档所用的输出清单、协方差配置及原生 SILAM 日志。

```bash
test "$(git rev-parse HEAD)" = "$CODE_SHA"
git diff --exit-code HEAD --
sha256sum -c "$R/binary.sha256"
(
  cd "$C"
  mkdir .run-started || exit 1
  test ! -e run.log && test ! -L run.log || exit 1
  test ! -e resources.log && test ! -L resources.log || exit 1
  set -C
  taskset -pc "$BASHPID" > cpu-affinity.txt
  "$GNU_TIME" -v "$BIN" "$C/case.ctrl" > run.log 2> resources.log
)
```

## 4. 分步验收和停机条件

检查入口在 `S` 读取已导出的 `S`、`D`、`R`、`BIN`、`IMG`，一次只传一个验收编号。先跑合成检查，再核真实产物。遇失败或缺失证据时停止对应下游，仍可推进无依赖的准备和已具备门槛的独立正演。

1. **输入和短正演**。A2 通过后可并行准备 ERA5、地表和观测，源图须等州界。各输入通过相应检查后，以先导气象验证 24 个完整输出时段和 120×80×6、闰年起积温日序 61/60 及气象读回。物理短例对比零源和有源、先干释放后引入湿例及下风输送。确认干沉降、湿例湿沉降和出流，逐项检验收支。首日未开花时零浓度符合预期，使用有花期的试件检查非零信号。

   ```bash
   python -B tests/bavaria/era5.py A3
   export Y=2020 MODE=pilot
   python -B preprocessing/01_prepare_era5.py --year "$Y" --mode "$MODE" --root "$D"
   python -B tests/bavaria/era5.py A4
   python -B tests/bavaria/surface.py A5
   python -B tests/bavaria/birch.py A6
   python -B tests/bavaria/epin.py A7
   python -B tests/bavaria/epin.py A8
   python -B tests/bavaria/forward.py A9
   python -B tests/bavaria/forward.py A10
   ```

2. **EXP1 和资格表（A12）**。先导资源评估和读入通过后补齐两季气象，逐年用当年掩膜和倍率 1 冷启动。检查每年的 2928 个完整小时和收支后，用该年 EXP1 执行观测 CLI 的 `--reference` 分支并复验 A8。冻结候选和留出分组，检查站点数、配对数、阈值及排除理由。
3. **同化数值门槛（A11）**。可与 EXP1 并行，从 `S` 运行 `python -B tests/bavaria/assimilation.py A11`。在 `$R/checks/A11` 使用同网格、同风、同源、同初值和同站点的诊断短窗。对恒定 100 与线性 0→100 的模拟，独立积分的预期均值分别为 100、50。将同一非零试例中的逐步瞬时采样、24 h 和 48 h 平均与独立梯形积分比较。检查内窗、末窗和紧邻窗口，延长一步补足独立参照末端。观测比较容差为 `max(0.01 粒/m³, 0.001×|参考值|)`。先核对采样时标、积分步及转储对应的控制量和代价序号。

   梯度短例使用单物种、无空间相关、单位标准差，物理背景全 1、控制增量为 0。选有排放且观测有非零残差的内格，同一初始状态下只改变该格源强。`gradient_da_` 若经 `control_to_file` 映回物理空间并加了背景，在单位映射下先减背景。以 ε=0.01、0.005、0.0025 作对称扰动，背景项在中心的方向导数为零。至少两档中心差分与伴随内积同号，差值除以两者绝对值的较大者须 ≤1%。两者接近零时换有信号的格点。另用正式协方差的短例核验代价下降、选中解及 `corr(100 km)=exp(-1)`。须有端点、梯度和状态重置的证据。若观测算子或梯度失败，生产只保留 EXP1，记录最小复现、误差及修复范围。经另行授权才可修改 Fortran。
4. **EXP2（A13）**。A11、A12 通过后逐年执行单窗 `4D_SEQ` 排放反演。预热至 03-09 23Z，窗长及间隔均为 `2711 hr`，同一年度仅一次分析。观测误差标准差为 6 粒/m³。以论文公式 `B=1000·corr` 作为线性初值，二维 x、y 相关尺度均为 100 km，`stdev_const=31.6227766`。记录原文文字与公式的差异、当前线性控制及前向负倍率置零、内置 L 曲线判据与选中方式。核对实际观测计数、初始和选中代价、有限非零梯度信号，以及日志中的 `Applying iteration`、`Analysis written to`。发现回退、过期轨迹、错年或空分析即停止。读回选中迭代的 `ems_scale`、物种与网格，保留模型自动回放的逐小时输出。回放只使用模型已应用的倍率。确认结果时同时核对输出轨迹、控制量和诊断。完成后执行 `python -B tests/bavaria/assimilation.py A13`。
5. **逐年 SPIn 与两年偏差校正（A14、A15）**。先对两年 EXP1/2 执行 SPIn CLI，运行 `python -B tests/bavaria/spin.py A14`。两年 EXP2 积分通过后，从原十个候选站按站年有效日 ≥30 重新筛选，不套用非零或 r 门槛。按站分别跨年累加同日配对的 EXP2 与观测 SPIn，再求模型/观测比。站点和格心转 EPSG:3035 后以 km 表示，用 `RBFInterpolator` 的 `kernel="linear"`、`smoothing=10`、`degree=0` 生成共用图。无合格站网、零分母、无效比例或缺失记录时暂停，保留失败证据。执行 `python -B tests/bavaria/bias.py A15`。
6. **EXP3（A16）**。按两年的选中分析分别运行倍率合并 CLI。保留原年度倍率及 SILAM 实际采用的有效年度倍率，计算 `pollen_corr = 有效年度倍率 / bias_ratio`。有源格无效除法或出现非物理因子即停止，保留原始 RBF 值。正式运行前，先用诊断副本验证全 1 场复现基线的逐时排放和近地面浓度（`rtol=1e-4, atol=1e-6`），并检查充分释放的单格在倍率 1.5 下得到 `1.5±0.015` 的排放比。两项诊断通过后，按第 3 节分别运行两年 EXP3，从 3 月 1 日冷启动，关闭同化，仅加载一次 `final_corr.nc`。两年真实输出就绪后执行 `python -B tests/bavaria/corrections.py A16` 并核验第 5 节的小时输出和收支，以及校正场年份、哈希和唯一性。缺真实结果或收支证据时将 A16 记为 `BLOCKED`。
7. **独立评价（A17）**。对两个 EXP3 执行 SPIn CLI 并复验 A14，再执行评价 CLI 及 `python -B tests/bavaria/evaluation.py A17`。核对六组输出、12 条唯一留出站年实验记录，以及同站同年跨实验的相同评价日期。报告配对 SPIn、日浓度 Bias（模拟减观测）、RMSE、Pearson r、有效日数、季节起止和三阶段排放地图差。起止取配对日累计首次达到各自季节总量 5%/95% 的日子，零总量记 NA，常量序列的相关性记未定义。记录域外源设定、仅两年校正、参数化差异、缺失和未通过项。验收记录齐全后才能报告复现完成。

## 5. 时间、输出与数量收支

- 每天的 NetCDF4 根据实际时间边界拼接，初始化快照不计为完整小时。查明全部 2928 个小时区间各出现一次，核对变量、维度、时刻和单位。保留每小时的三维浓度（粒/m³）和二维排放、干沉降、湿沉降通量（粒/(m²·s)）。近地面取 0–50 m 第一层（中心 25 m）。
- 站点与主评价窗为 Europe/Berlin `[03-10 00:00, 07-01 00:00)`，即 UTC `[03-09 23:00, 06-30 22:00)`，113 个本地日、2711 小时。用站点原始 `from/to` 匹配模型，按 [SILAM 站点读取器](../source/observations_in_situ.silam.mod.f90) 投影后取 Fortran 连续索引的 `floor` 及第一层，用程序报告或逐格标记场回读。逐日比较保留真实有效记录并标注重叠。站点 SPIn 只加总各站两边都有效的日期，格点 SPIn 独立对全部完整且不重叠的本地自然日先求各日平均再求和。缺小时或缺日时保留缺测证据。
- 各正式正演和短测用完整矩形域核算。格面积乘小时平均排放通量再乘 3600 s 得注入量 `E`，干、湿沉降同理。用全域 `__src` 积分或对应累积差复核注入，用 `TOTAL MASS REPORT` 的同段首末差核对库存、沉降及边界量。确认时间段、物种短名、打印精度、重置点和反演后的排放是否已缩放。只取正演段，避免混入迭代诊断或子域重复项。日志定义见 [注入量报告](../source/dispersion_supplementary.silam.mod.f90) 和 [总量报告](../source/pollution_cloud.silam.mod.f90)。
- 按粒数核对 `E + ΔIncoming = Δ(InAir + DryDep + WetDep + Outgoing + Garbage)`。单列净流出与数值丢弃，单位换算后守恒残差及通量积分对日志差均须 ≤`max(1 粒, 0.01×累计注入量)`。无源且零初始试例各项为零。缺注入、边界或缩放证据时暂停，记为 `BLOCKED`，禁止从等式反推缺项。

## 6. 记录、冲突与恢复

- 运行目录保留 `case.ctrl`、`source.ini`、所用输出清单和协方差、`run.log`、`resources.log`、`cpu-affinity.txt`、SILAM 原生日志和 `manifest.json`。记录代码 SHA、`BIN` SHA256、环境和库版本、来源及输入哈希、网格、UTC、命令、返回码、起止时间、实际 CPU 亲和性、并发线程预算、内存、网络传输字节、输出清单和校验值、通过或失败原因。`$R/checks/<ID>/` 下保留验收命令、阈值、关键实测值、实际结果与审核者。数据、日志、输出及凭据只留在受限运行环境。
- 使用 `sha256sum` 生成列表，重用前以 `sha256sum -c` 复核，检查制作该输入的代码 SHA、网格、时段和数据版本。ERA5 只在对象版本、字节范围和分区校验一致时续传，破损或缺项分区在独立位置重取验证。保留失败现场，在新检查目录或新 `RUN_ID` 中重跑，避免混入旧输出或已带 `pollen_total` 的重启状态。遇目录冲突、版本不同步或缺失证据先停对应任务。环境发生调整时，在交付中提示同步维护 Dockerfile。

## 参考资料与归属

- Mariel Suarez‑Suarez 等，*A numerical forecast for birch and grasses pollen concentration in Germany*，*Aerobiologia*（2026）。本实验取其标准配置的起止积温。[仓库 LaTeX 版](a-numerical-forecast-for-birch-and-grasses-pollen-concentration-in-germany/a-numerical-forecast-for-birch-and-grasses-pollen-concentration-in-germany.tex) · [原刊及完整署名](https://doi.org/10.1007/s10453-026-09946-5)
- Mikhail Sofiev 等，*European pollen reanalysis, 1980–2022, for alder, birch, and olive*，*Scientific Data*（2024）。表 1、式 (1)–(5)、(9) 及技术验证提供源项、反演和校正依据。[仓库 LaTeX 版](european-pollen-reanalysis-1980-2022-for-alder-birch-and-olive/european-pollen-reanalysis-1980-2022-for-alder-birch-and-olive.tex) · [原刊及完整署名](https://doi.org/10.1038/s41597-024-03686-2)

两篇论文按原刊的署名 4.0 国际许可收录，文稿和插图分别转为 LaTeX 和 JPEG，原文另行标注的第三方材料继续适用其权利说明和来源。该说明适用于论文，项目代码依其自身许可证。[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
