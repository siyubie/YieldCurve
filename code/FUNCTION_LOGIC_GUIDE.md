# FUNCTION_LOGIC_GUIDE

## 1. 整体流程总览

这份文档对应下面 3 个源码文件：

- `run_experiment.R`
- `experiment_utils.R`
- `Function.R`

如果只看主流程，可以按下面这条线往下走：

`run_experiment.R`  
-> `ReadSingleExperimentConfig`  
-> `BuildOutputPaths / CreateOutputDirectories / StartExperimentLogging`  
-> `RunConfiguredExperiment`  
-> `BuildModelSpec / LoadInitialValues / BuildPriorSpec / LoadExperimentData`  
-> `SplitTree`  
-> `FirstSplit`  
-> `GibbsSampler`  
-> `FFBS`  
-> `EstimateMargLik / ChibMargLik`  
-> `IdentiParameter`  
-> `SaveRegimeOutputs`  
-> `ResSummary`

把这条主链翻成中文，可以理解成：

1. `run_experiment.R` 只是脚本入口，负责把配置读进来，把依赖和函数文件 source 进去。
2. `RunConfiguredExperiment` 是真正的总调度器，负责把配置、初值、数据、并行、树分裂、参数整理、结果导出串起来。
3. `SplitTree + FirstSplit` 负责找最优 regime 切分。这里不是普通树模型，而是对每个候选切分都重新估计一次状态空间模型，再比较 marginal likelihood。
4. `GibbsSampler + FFBS` 负责后验抽样。`FFBS` 先给潜在状态路径，其他参数更新都建立在这条状态路径上。
5. `EstimateMargLik` 负责候选 split 的模型比较。当前代码固定使用 observed-data Chib 路径。
6. `IdentiParameter + SaveRegimeOutputs + ResSummary` 负责把 MCMC 抽样结果整理成 regime 参数、表格、tex 文件和误差汇总。

## 2. 主入口：run_experiment.R

### 这个文件在干什么

`run_experiment.R` 是一个很薄的启动脚本，本身不承载模型估计逻辑。它做的事情主要有 4 件：

1. 确定 `code_dir`，也就是当前代码目录。
2. 读取命令行参数，拿到 `run_id` 和配置文件路径。
3. `source("experiment_utils.R")`，先加载配置与总控函数。
4. 读取单条实验配置，建立输出目录和日志，再加载 R 包、`source("Function.R")`，最后调用 `RunConfiguredExperiment(...)`。

### 你检查这个文件时重点看什么

- 它是不是只负责“启动”和“装配环境”，而不是写业务逻辑。
- 最终真正进入业务主线的地方只有一处：`RunConfiguredExperiment(experiment, ...)`。
- 也就是说，如果你想看模型怎么跑，不要在这里停太久，直接跳到 `RunConfiguredExperiment`。

## 3. 配置、初始化与总控：experiment_utils.R

这一层可以理解成“把实验跑起来所需的一切前置准备”。

### 3.1 配置解析

这一组函数负责把 csv 配置行解析成一个结构化的 `experiment` 对象。

- `ScalarField`：安全读取可选字段。
- `RequiredScalarField`：读取必填字段，缺了就报错。
- `ParseDelimitedField`：把像 `a;b;c` 这样的配置字符串拆成向量。
- `ParseNumericDelimitedField`：把分号分隔的数字字符串拆成数值向量。
- `NormalizeExperimentConfig`：这是配置解析的核心，会把一行配置标准化成后面代码统一使用的 `experiment` 列表，并做一部分合法性检查。
- `ReadExperimentConfig`：读取整个配置 csv，可按 `run_id` 或 `active` 过滤。
- `ReadSingleExperimentConfig`：最终拿到本次运行真正使用的那一条实验配置。

这一组的核心意义是：后面的代码几乎都假设 `experiment` 已经是干净、完整、可直接用的。

### 3.2 模型维度与默认模板

这一组函数负责把“这次实验用了哪些宏观变量、多少维状态、多少期收益率”这些信息固定下来。

- `CanonicalMacroKey`：把不同宏观变量名映射到模板内部认识的标准 key。
- `DefaultTemplateBundle`：提供默认初值模板和默认先验模板。
- `BuildModelSpec`：根据 `experiment` 生成模型结构说明，比如 `d`、`N`、`tau`、状态变量名、观测变量名等。
- `BuildDefaultInitialValues`：按照 `model_spec` 把默认模板裁剪或扩展成当前模型需要的初值。
- `BuildPriorSpec`：根据实验配置和初值构建先验对象。

这一组的关键是：它把“这次模型到底长什么样”说清楚了。后面大量代码都依赖这里生成的 `d`、`N`、`name_yields`、`tau` 等全局对象。

### 3.3 初值加载

这一组函数负责把初值从模板、`init_package.json` 或 `rds` 中读出来，并整理成统一格式。

- `RebuildInitArray`：把 json 里的数组描述还原成 R 里的矩阵或向量。
- `ReadInitPackageJson`：读取 `init_package.json`。
- `ValidateInitialValues`：检查初值维度是否和当前模型匹配。
- `LoadInitialValues`：初值加载总入口，会根据 `init_source` 决定从模板、JSON 目录、JSON 文件或 `rds` 中读取。

这组函数的作用比较直接：保证进入采样器前，`F0`、`P0`、`init_A`、`init_H`、`init_mu`、`init_Q`、`lambda0` 都已经准备好。

### 3.4 输出与日志

这一组函数负责创建运行目录、记录日志和保存配置快照。

- `BuildOutputPaths`：生成本次实验的输出目录结构。
- `CreateOutputDirectories`：真正创建目录。
- `SaveExperimentConfigUsed`：把本次实际使用的配置写一份到输出目录。
- `StartExperimentLogging`：开启日志 sink。
- `StopExperimentLogging`：写入日志结束标记并关闭 sink。
- `AssignExperimentGlobals`：把模型维度、先验、初值、输出路径等对象写进 `.GlobalEnv`，供 `Function.R` 中大量函数直接使用。

这里最值得注意的是 `AssignExperimentGlobals`。这套代码不是完全函数式写法，而是大量依赖全局变量，所以看 `Function.R` 时要默认很多对象来自这里。

### 3.5 核心函数：RunConfiguredExperiment

#### 函数名

`RunConfiguredExperiment`

#### 目的

它是整个实验的总调度器。它不做某一个局部统计步骤，而是把“配置解释、初值准备、数据加载、并行环境、树分裂、参数整理、结果导出”全部串起来。

#### 输入 / 输出

- 输入：
  - `experiment`：已经标准化好的实验配置。
  - `code_dir`：代码目录。
  - `output_paths`：输出目录对象，可选。
  - `log_state`：日志状态对象，可选。
- 输出：
  - 返回一个列表，至少包含 `experiment`、`model_spec`、`output_paths`。
  - 更重要的是它会在输出目录里写下大量 `.RData`、`.csv`、`.rds`、`.xlsx`、`.tex` 文件。

#### 在整体流程中的位置

它是主入口脚本之后真正进入业务逻辑的第一站，也是最重要的一层总控。

#### 重点

- 它先调用 `BuildModelSpec`、`LoadInitialValues`、`BuildPriorSpec`，把模型结构、初值和先验搭好。
- 它会把这些对象通过 `AssignExperimentGlobals` 写进全局环境，所以后面的函数可以直接使用 `d`、`N`、`F0`、`P0`、`name_yields` 等变量。
- 它会通过 `LoadExperimentData` 读入收益率和 split 数据，并合并成后面树分裂要用的 `yields_char`。
- 它会建立候选切分集合 `candidate = expand.grid(cut, var)`，这就是每次分裂时要遍历的候选池。
- 它会搭建并行集群，把 `Function.R` source 进 worker，再把运行时需要的全局对象 export 给 worker。
- 当前这份 bundle 只在 `for (i in seq_len(num_insyears))` 的最后一个 in-sample 窗口执行真正的树分裂与参数汇总，也就是 `if (i == num_insyears)` 那一支。
- 真正的模型估计主线是：
  - `SplitTree(data_ins, ...)`
  - `IdentiParameter(new_insdata, hat.paras, ...)`
  - `SaveRegimeOutputs(...)`
- 最后它还会调用 `ResSummary`，生成 one-tree 的样本内残差汇总。

一句话概括：你如果想知道“整套程序到底先做什么、后做什么”，就先看这个函数。

## 4. 模型、采样与分裂树：Function.R

`Function.R` 是真正的核心文件。里面既有状态空间模型的滤波和采样，也有边际似然评估、树分裂、参数整理和导出函数。

### 4.1 状态空间与滤波

这一组负责潜在状态 `F_t` 的推断，以及给边际似然计算提供 log likelihood。

- `FFBS`：前向滤波后向抽样，是潜在状态路径抽样核心。
- `KalmanLogLik`：只计算 Kalman log likelihood，不做状态抽样。

#### 核心函数：FFBS

##### 函数名

`FFBS`

##### 目的

给定当前参数值后，利用状态空间模型先做 forward filtering，再做
backward sampling，抽取潜在状态路径 `F_{1:T}`；随后再抽取第一期之前的
latent presample state `F_pre`。

##### 输入 / 输出

- 输入：
  - presample state 的先验均值与协方差：`state` (`F0`), `Pstate` (`P0`)
  - 初始转移矩阵：`init_A`
  - 各 regime 的参数：`Hlist`, `Alist`, `mulist`
  - 观测误差协方差：`Q`
  - regime 路径：`regime`
  - 因子载荷矩阵：`Lambda`
  - 样本长度和观测：`T`, `y`
- 输出：
  - `F`：一条长度为 `T` 的潜在状态路径
  - `F_pre`：从 `p(F_pre | F_1, H_{z_1})` 抽到的 presample state
  - `forward_filter_loglik`：forward filter 部分逐期预测密度累加值，用作采样诊断

##### 在整体流程中的位置

它被 `GibbsSampler` 在每一轮迭代一开始调用。

##### 重点

- forward 部分用当前参数做 Kalman filter，逐期更新 `a`, `m`, `R`, `C`。
- backward 部分从最后一期开始往前抽样，得到整条 `F_t` 路径。
- `F0`、`P0` 是固定的先验参数；`F_pre` 才是每轮更新的 latent state。
- `H` 更新的第一期 residual 使用
  `F_1 - init_A %*% F_pre`。Kalman likelihood 则继续对
  `F_pre ~ N(F0, P0)` 积分，两者属于同一概率模型。
- `GibbsSampler` 里后续对 `Q`、`H`、`A`、`mu`、`lambda` 的更新，都是在这条新抽到的 `F` 上进行的。
- 所以这不是一个孤立工具函数，而是整套 Gibbs 更新的起点。

### 4.2 lambda 与数值稳定工具

这一组大多是辅助函数，主要服务于 lambda 更新、边际似然计算和数值稳定。

- `def_lambda`：根据单个衰减参数 `lambda` 构造 Nelson-Siegel 风格的载荷矩阵 `Lambda`。
- `logspace_add` / `log_mean_exp` / `log_sum_exp`：防止 underflow 的对数域运算。
- `safe_round`：用于打印诊断信息。
- `dmvnorm_log`、`log_multivariate_gamma`、`log_inverse_gamma_density`、`log_inverse_wishart_density`：若干对数密度工具。

这些函数本身不决定业务流程，但很多关键函数都依赖它们维持数值稳定。

### 4.3 边际似然与 Chib

这一组负责把 MCMC 样本转成 marginal likelihood，用来比较候选 split。

- `theta_from_draw`：把一次 named MCMC draw 拆成结构化 `theta` 对象。
- `log_spike_slab_density` / `log_prior_theta`：后验先验块相关工具。
- `SelectChibThetaStar`：从保留 draws 中选择 approximate posterior mode。
- `BuildChibConfig`：把 lambda grid、A 截断正态 GHK 次数和 GHK seed 收进显式 Chib 配置。
- `EstimateChibPosteriorOrdinate`：按 Chib general case 运行 reduced Gibbs 并估计 posterior ordinate。
- `ChibMargLik`：Chib marginal likelihood 入口。
- `EstimateMargLik`：统一调度入口。
- `BuildCandidateDiagnostics` / `PrintCandidateDiagnostics` / `CandidateDiagnosticsToDataFrame`：把 split 候选的 marginal likelihood 诊断整理出来。

#### 核心函数：EstimateMargLik

##### 函数名

`EstimateMargLik`

##### 目的

作为统一入口，调用 `ChibMargLik` 来估计 marginal likelihood。

##### 输入 / 输出

- 输入：
  - `sampler_result`：GibbsSampler 返回的完整抽样结果
  - `regime`
  - `T`, `y`
  - `sampler_context`：GibbsSampler 构造出的显式先验/初值/维度上下文
  - `chib_config`：`BuildChibConfig` 构造出的 Chib tuning 配置
- 输出：
  - 一个列表，至少包含 `logml`、`method`、`diagnostics`

##### 在整体流程中的位置

它在 `FirstSplit` 里面被调用，用来评价当前候选 split 的模型优劣。

##### 重点

- `EstimateMargLik` 没有 method 参数；当前代码路径固定为 observed-data Chib。
- `EstimateMargLik` 不从全局环境读取 Chib tuning 参数；调用方必须显式传入 `sampler_context` 和 `chib_config`。
- `FirstSplit` 直接通过 Chib 计算 `logml`，不保留旧的多方法切换接口。
- 这让公开版的代码路径、配置和输出标签都保持一致。

#### 核心函数：ChibMargLik

##### 函数名

`ChibMargLik`

##### 目的

用 Chib 的思路估计 marginal likelihood：先选一个后验代表点，再计算该点的后验核和 posterior ordinate，最后相减得到 `logml`。

##### 输入 / 输出

- 输入：
  - `sampler_result`, `regime`, `T`, `y`
  - `sampler_context`
  - `chib_config`
- 输出：
  - 包含 `logml`、`method`、`diagnostics` 的列表

##### 在整体流程中的位置

它由 `EstimateMargLik` 调用，是当前代码固定使用的 marginal likelihood 计算路径。

##### 重点

- 它先用 `SelectChibThetaStar` 从保留的 posterior draws 中选择 approximate posterior mode。
- 代表点的 posterior kernel 是 observed-data `log p(y | theta*) + log pi(theta*)`，不再包含 unconstrained 变换的 Jacobian。
- posterior ordinate 按 Chib general case 拆为 `Q -> H -> mu -> lambda -> A`。
- 第一个 block `Q` 用 full Gibbs draws 平均；后续 blocks 用固定前面 theta blocks 的 reduced Gibbs runs 平均。
- `lambda` 这一块的 reduced Gibbs run 固定 `Q = Q*`、`H = H*`、`mu = mu*`，但 `lambda` 本身仍继续用 normal random-walk MH 更新；估计 lambda ordinate 时，对每个 reduced draw 计算归一化后的 `p(lambda* | y, F, Q*, mu*)` 并取 log-mean。
- 到 `A` 这一块时，`Q`、`H`、`mu`、`lambda` 都已经固定为 `theta*`，因此该 reduced Gibbs run 不再更新 `lambda`，只继续重抽 latent `F`、`gamma` 和尚未固定的 `A`。
- nested diagnostics 会保留每个 reduced run 的 seed、retained draw 数和 lambda MH acceptance rate；flat CSV 只保存候选比较需要的标量摘要。
- 最终公式是：`logml = log_kernel_star - posterior_ordinate`。
- `gamma` 和 `F` 是 latent/augmentation variables，会在 reduced Gibbs 中重新抽样，但 `gamma` 不作为 theta ordinate block 单独乘进分母。

### 4.4 Gibbs 条件分布评估

这组函数主要是给 Chib posterior ordinate 服务，用来显式计算各条件块的条件密度。

- `lambda_residual_quadratic`
- `log_lambda_conditional_kernel`
- `lambda_mh_log_accept_ratio`
- `log_trapezoid_integral_exp`
- `log_lambda_conditional_density_normalized`
- `van_der_corput` / `first_primes`
- `build_mu_conditional_params` / `log_mu_conditional_density`
- `build_H_conditional_params` / `log_H_conditional_density`
- `build_Q_conditional_params` / `log_Q_conditional_density`
- `vec_A_transpose`
- `build_A_conditional_stats`
- `build_A_conditional_params`
- `log_A_gaussian_conditional_density`
- `estimate_mvn_rectangle_prob_ghk`
- `log_A_truncation_normalizer`
- `log_A_truncated_conditional_density`
- `gamma_conditional_probability`
- `sample_Q_given_F_mu_lambda` / `sample_H_given_F_A` / `sample_gamma_given_F_H`
- `sample_A_given_F_H_gamma` / `sample_mu_given_F_Q_lambda` / `sample_lambda_given_F_Q_mu`
- `RunGibbsChain`
- `SelectChibThetaStar`
- `EstimateChibPosteriorOrdinate`

这一组你可以先知道它们的总体任务：它们不是主流程入口，而是为了把 Chib 方法需要的 posterior ordinate 分块算清楚。

### 4.5 核心采样器：GibbsSampler

#### 函数名

`GibbsSampler`

#### 目的

在固定 regime 路径下，对状态空间模型参数进行 MCMC 抽样，得到一串 posterior draws。

#### 输入 / 输出

- 输入：
  - MCMC 控制参数：`mcmc_step`, `M`, `burnin`
  - regime 相关对象：`regime`
  - 初值相关对象：`F0`, `P0`, `init_A`, `init_H`, `init_mu`, `init_Q`, `init_gamma0`, `lambda0`
  - 观测：`T`, `y`
  - 其他控制项：`max_sampleA`, `rng_seed`
- 输出：
  - `sampler_result`：包含 `draws`、`retained_indices`、`diagnostics`、`config`、`sampler_context`。
  - 每个 draw 使用 named fields 保存：`Q`、`Hlist`、`Alist`、`mulist`、`lambda`、`F_path`、`gamma_draws`。
  - `gamma_draws` 是 latent augmentation draw，不属于 Chib 里的 `theta` block；`theta_from_draw()` 会明确排除它。

#### 在整体流程中的位置

它在 `FirstSplit` 中被调用，是每个候选 split 下最耗时、最核心的参数抽样步骤。

#### 重点

- 每轮 Gibbs 迭代的顺序非常重要：
  - 先用 `FFBS` 抽 `F`
  - 再更新 `Q`
  - 再更新各 regime 的 `H`
  - 再更新各 regime 的 `gamma`
  - 再更新各 regime 的 `A`
  - 再更新各 regime 的 `mu`
  - 最后用 MH 更新 `lambda`
- `A` 的对角元素被限制在 `(-1, 1)`，这是稳定性约束。
- `gamma` 是 spike-and-slab 选择变量，控制 `A` 中非对角元素的收缩/选择。
- `lambda` 不是纯 Gibbs，而是 normal random-walk MH step；proposal variance 由 `lambda_proposal_variance` 控制。
- 这套 sampler 最后保存的是“全路径抽样结果”，后面的 `IdentiParameter` 和 `EstimateMargLik` 都要吃这个输出。

### 4.6 树分裂与候选比较

这一组负责根据 split 变量和 cut 候选，把样本切成不同 regime，并通过 marginal likelihood 选择最优切分。

- `ResolveSplitSeed`：为每个节点和候选 split 构造稳定的随机种子。
- `FirstSplit`：单个候选 split 的评估器。
- `write_logtxt`：输出树结构日志文件。
- `SplitTree`：树分裂总入口。
- `FindClusterEachObservation` / `FindCluster`：把观测根据训练好的树映射到 leaf node / regime。

#### 核心函数：FirstSplit

##### 函数名

`FirstSplit`

##### 目的

评估某个节点上某一个候选 split 是否值得采用。

##### 输入 / 输出

- 输入：
  - `data`：当前训练样本
  - `k`：候选 split 在 `candidate` 表中的索引
  - `this_node`：当前准备分裂的节点编号
- 输出：
  - 一个列表，包含：
    - `logml`：该候选 split 的 marginal likelihood
    - `paras`：该候选 split 下的 MCMC 抽样结果
    - `marglik_fit`：当前候选 split 的 Chib marginal likelihood 结果对象
    - `forward_filter_loglik_mean`
    - `diagnostics`

##### 在整体流程中的位置

它由 `SplitTree` 在并行循环里大量调用。每个待分裂节点、每个候选 cut/var 都会走一次这里。

##### 重点

- 它首先根据候选 cut 和 split 变量，把当前节点切成左右两个新 leaf node。
- 如果切完后有任何 leaf node 的样本数低于 `min_num_regime`，它直接返回失败结果。
- 如果切分合法，它会重新构造 `leafnode -> regime` 映射，再基于这个 regime 路径重新估计整个状态空间模型。
- 真正的重计算发生在：
  - `GibbsSampler(...)`
  - `EstimateMargLik(...)`
- 所以 `FirstSplit` 不是“算一个简单 split score”，而是“在当前候选切分下重新跑一遍完整模型，然后比较 marginal likelihood”。
- 它最后还会通过 `BuildCandidateDiagnostics` 生成诊断信息，方便后续查看每个候选为什么被选中或淘汰。
- SplitTree 保存两层诊断：`diagnostics_all` 是平铺标量，供 CSV/log 使用；`nested_diagnostics_all` 和 `selected_marglik_fit` 保留完整 Chib nested diagnostics，供 RDS 追查 reduced-run 细节。

#### 核心函数：SplitTree

##### 函数名

`SplitTree`

##### 目的

在给定训练样本上，逐步构造最终的 regime tree。

##### 输入 / 输出

- 输入：
  - `data`
  - `char_log`
  - `char_log_year`
- 输出：
  - `newdata`：附带 `leafnode` 和 `regime` 的训练样本
  - `tree`：树结构列表
  - `paras`：最终被选中树下的 MCMC 抽样结果
  - `split_diagnostics`：每轮 split 的诊断信息

##### 在整体流程中的位置

它在 `RunConfiguredExperiment` 中被调用，是 regime 切分这部分的总控函数。

##### 重点

- 它会从根节点开始，不断尝试分裂，直到叶子数达到 `max_leafnode` 或没有任何合法且改进的 split。
- 在每一轮里，它不是只看一个候选，而是：
  - 对每个当前可分裂节点
  - 对每个候选 `(cut, var)`
  - 并行调用 `FirstSplit`
- 然后收集所有候选的 `logml`，选出当前最优的那个 split。
- 选中后才真正更新 `data$leafnode`、`node_list` 和 `Treelist`。
- 也就是说，这里不是 CART 那种局部 impurity 下降，而是“完整模型比较驱动的 tree split”。
- 最终它还会把 leaf node 编号映射成 regime 编号，并输出树结构日志。

### 4.7 参数识别与汇总

这一组负责把 MCMC 原始抽样结果整理成更适合解释和导出的参数对象。

- `Coverage95`：检查矩阵元素的 95% 后验区间是否跨 0。
- `Coverage95_vec`：向量版本。
- `IdentiParameter`：参数整理总入口。

#### 核心函数：IdentiParameter

##### 函数名

`IdentiParameter`

##### 目的

把 `hat.paras` 里的 retained MCMC draws 整理成 regime 级别的参数摘要，包括均值、标准差、95% 显著性标记，以及拟合值。retained draws 由 `get_retained_draws()` 统一取得，因此同时遵守 `burnin` 和 `mcmc_step`。

##### 输入 / 输出

- 输入：
  - `data`：已经带有 `regime` 和 `leafnode` 的样本
  - `hat.paras`：`GibbsSampler` 的输出
  - `y`
  - `i`
  - `num_insyears`
- 输出：
  - `para_list`
  - `fitted_y`
  - `fitted_y_onetree`

##### 在整体流程中的位置

它在 `RunConfiguredExperiment` 里紧跟 `SplitTree` 之后被调用。

##### 重点

- 它不是重新估计模型，而是对现有 MCMC draws 做后处理。
- 它会对 `Q`、每个 regime 的 `H`、`A`、`mu`、以及共享参数 `lambda` 分别求：
  - posterior mean
  - posterior sd
  - 95% 区间是否跨 0
- 它还会把 burn-in 后的状态路径 `F` 做平均，结合 `hat.Lambda` 和各 regime 的 `mu` 生成拟合值 `hat.y`。
- 它最终产出的 `para_list` 很关键，因为后面的 `SaveRegimeOutputs`、`CalPred` 等函数都依赖它。
- 你检查它时，重点要看它如何把原始 `hat.paras[[...]]` 里的嵌套列表拆成“可解释的 regime 参数对象”。

### 4.8 结果导出与预测

这一组负责把最终 regime 解释结果写成表格/tex，并根据估计参数构造预测值。

- `GetStateFactorNames` / `GetYieldFactorNames` / `GetMacroFactorNames` / `GetObservedNames`：名称辅助。
- `FormatSplitVariableHuman` / `ExtractSplitCutValue` / `BuildLeafConditionPath` / `CollapseConditionPath`：把树结构翻译成人可读条件。
- `BuildRegimeContext` / `BuildRegimeMonthMembership` / `BuildRegimeMonthCountByYear`：建立 regime 与月份、leaf node 的映射。
- `BuildMacroSpanningDetail` / `BuildRegimeSummaryTable`：生成 regime 摘要和 macro-spanning 说明。
- `BuildParameterLongTable` / `BuildMatrixSheet` / `BuildMuSheet` / `BuildQSheet` / `BuildSharedParameterSheet`：整理导出表格。
- `BuildSummaryTextSheet` / `BuildConditionPathSheet`：补充文本说明。
- `FormatMatrixForTex` / `MatrixToTexLines` / `VectorToTexLines` / `BuildRegimeParameterTex`：生成 tex 输出。
- `SanitizeSheetName` / `WriteWorkbookWithR`：写 xlsx。
- `SaveRegimeOutputs`：导出总入口。
- `CalPred`：根据估计参数构造预测值。
- `ResSummary`：对预测误差做汇总。

#### 核心函数：SaveRegimeOutputs

##### 函数名

`SaveRegimeOutputs`

##### 目的

把最终得到的 regime 解释结果整理并写出为 `.xlsx` 和 `.tex` 文件。

##### 输入 / 输出

- 输入：
  - `data`
  - `treelist`
  - `para_list`
  - `output_dir`
  - `file_prefix`
  - `digits`
- 输出：
  - 包含 `summary`、`month_membership`、`count_by_year`、`macrospanning`
  - 以及输出文件路径 `workbook_path`、`tex_path`

##### 在整体流程中的位置

它在 `IdentiParameter` 之后调用，属于估计完成后的结果组织与导出层。

##### 重点

- 它不参与参数估计，不会改变 posterior draws。
- 它的工作是把 `tree + para_list` 翻译成更适合人读的结构：
  - regime 和 leaf node 的映射
  - 每个 regime 对应的条件路径
  - 各年份/各月份的 regime 归属
  - `A/H/mu/Q/lambda` 的表格
  - macro-spanning 结果
- 如果你在检查“最后给论文或分析者看的表是怎么来的”，就要重点看这个函数。

#### 核心函数：CalPred

##### 函数名

`CalPred`

##### 目的

使用已经整理好的 regime 参数，构造 out-of-sample 或拟合期的预测值。

##### 输入 / 输出

- 输入：
  - `data`：已经有 `regime` 的数据
  - `para_list`
- 输出：
  - `oos_y`：预测得到的观测向量

##### 在整体流程中的位置

它属于后处理预测层，建立在 `IdentiParameter` 产出的 `para_list` 上。

##### 重点

- 它会先从 `para_list` 中取出每个 regime 的 `A_mean`、`mu_mean`、共享 `hat_Lambda` 和最后一期 in-sample 状态 `hat_F`。
- 然后用状态转移方程递推出样本外的 `F_t`。
- 再用观测方程 `Lambda * F_t + Lambda * mu` 生成预测的 `y_t`。
- 这里没有再加入随机误差项，所以它本质上是条件均值预测。

#### 核心函数：ResSummary

##### 函数名

`ResSummary`

##### 目的

对真实值和预测值之间的误差做汇总，生成可直接查看的残差统计表。

##### 输入 / 输出

- 输入：
  - `real`
  - `pred`
- 输出：
  - 一个矩阵，包含 `Mean`、`Std`、`Min`、`Max`、`MAE`、`RMSE` 类统计量，以及若干按期限分组的平均结果

##### 在整体流程中的位置

它位于最后一层结果汇总，当前在 `RunConfiguredExperiment` 中用于生成 one-tree 样本内残差汇总。

##### 重点

- 它先按单个观测维度计算 residual summary。
- 然后再按期限段做二次汇总：
  - `3-12m`
  - `24-48m`
  - `60-120m`
  - `Average`
- 所以它不是简单返回逐变量误差，而是已经带有“按期限聚合”的结果。

## 5. 辅助函数归类索引

这一节不展开每个简单函数的“重点”，只给你一个查找地图。

### 配置与路径辅助

- `ScalarField`
- `RequiredScalarField`
- `ParseDelimitedField`
- `ParseNumericDelimitedField`
- `IsAbsolutePathString`
- `ResolvePath`
- `SanitizeTag`

用途：把 csv 配置安全地读成程序可用对象，并处理路径和 tag。

### 默认模板与初值重建

- `CanonicalMacroKey`
- `DefaultTemplateBundle`
- `LookupNamedOrDefault`
- `BuildTemplateVector`
- `BuildTemplateMatrix`
- `RebuildInitArray`
- `ReadInitPackageJson`
- `ValidateInitialValues`

用途：构造默认初值、从 `init_package.json` 恢复初值、检查初值维度。

### 观测和全局环境准备

- `BuildModelSpec`
- `BuildDefaultInitialValues`
- `BuildPriorSpec`
- `BuildOutputPaths`
- `CreateOutputDirectories`
- `SaveExperimentConfigUsed`
- `StartExperimentLogging`
- `StopExperimentLogging`
- `AssignExperimentGlobals`
- `LoadExperimentData`

用途：把实验环境、输入数据和全局对象一次性准备好。

### lambda 与数值工具

- `def_lambda`
- `logspace_add`
- `log_mean_exp`
- `log_sum_exp`
- `safe_round`
- `dmvnorm_log`
- `log_multivariate_gamma`
- `log_inverse_gamma_density`
- `log_inverse_wishart_density`

用途：支持 lambda 更新、密度计算和数值稳定。

### Chib 条件块工具

- `theta_from_draw`
- `log_spike_slab_density`
- `log_prior_theta`
- `lambda_residual_quadratic`
- `log_lambda_conditional_kernel`
- `lambda_mh_log_accept_ratio`
- `log_trapezoid_integral_exp`
- `log_lambda_conditional_density_normalized`
- `van_der_corput`
- `first_primes`
- `build_mu_conditional_params`
- `log_mu_conditional_density`
- `build_H_conditional_params`
- `log_H_conditional_density`
- `build_Q_conditional_params`
- `log_Q_conditional_density`
- `vec_A_transpose`
- `build_A_conditional_stats`
- `build_A_conditional_params`
- `log_A_gaussian_conditional_density`
- `estimate_mvn_rectangle_prob_ghk`
- `log_A_truncation_normalizer`
- `log_A_truncated_conditional_density`
- `gamma_conditional_probability`
- `sample_Q_given_F_mu_lambda`
- `sample_H_given_F_A`
- `sample_gamma_given_F_H`
- `sample_A_given_F_H_gamma`
- `sample_mu_given_F_Q_lambda`
- `sample_lambda_given_F_Q_mu`
- `RunGibbsChain`
- `SelectChibThetaStar`
- `EstimateChibPosteriorOrdinate`

用途：给 marginal likelihood 尤其是 Chib posterior ordinate 提供块级条件密度计算。

### split 诊断与树结构辅助

- `ResolveSplitSeed`
- `write_logtxt`
- `BuildCandidateDiagnostics`
- `PrintCandidateDiagnostics`
- `CandidateDiagnosticsToDataFrame`
- `FindClusterEachObservation`
- `FindCluster`

用途：保证 split 过程可复现、可诊断、可把观测重新映射回训练好的树。

### regime 解释与导出辅助

- `GetStateFactorNames`
- `GetYieldFactorNames`
- `GetMacroFactorNames`
- `GetObservedNames`
- `FormatSplitVariableHuman`
- `ExtractSplitCutValue`
- `BuildLeafConditionPath`
- `CollapseConditionPath`
- `BuildRegimeContext`
- `BuildRegimeMonthMembership`
- `BuildRegimeMonthCountByYear`
- `BuildMacroSpanningDetail`
- `BuildRegimeSummaryTable`
- `BuildParameterLongTable`
- `FormatNumericMatrix`
- `BuildMatrixSheet`
- `BuildMuSheet`
- `BuildQSheet`
- `BuildSharedParameterSheet`
- `BuildSummaryTextSheet`
- `BuildConditionPathSheet`
- `FormatMatrixForTex`
- `MatrixToTexLines`
- `VectorToTexLines`
- `BuildRegimeParameterTex`
- `SanitizeSheetName`
- `WriteWorkbookWithR`

用途：把 regime 结果组织成适合人读、适合写表和写 tex 的形式。

## 6. 建议检查顺序

如果你接下来要逐个函数人工检查，建议按下面顺序看。

### 第一步：先看总控

先看 `RunConfiguredExperiment`。

目的：先搞清楚整套程序先后顺序，不然一上来钻进 `GibbsSampler` 很容易迷路。

### 第二步：看树怎么切

再看 `SplitTree` 和 `FirstSplit`。

目的：先明白 regime 不是预先给定的，而是通过候选 split 比较选出来的。

### 第三步：看采样核心

再看 `GibbsSampler` 和 `FFBS`。

目的：明确每轮 MCMC 里到底更新了什么，更新顺序是什么，潜在状态 `F` 是怎么来的。

### 第四步：看为什么这个 split 被选中

再看 `EstimateMargLik` 和 `ChibMargLik`。

目的：明确候选 split 的优劣到底是按什么标准决定的，以及当前为什么固定走 observed-data Chib 路径。

### 第五步：看结果怎么变成人能读的对象

最后看 `IdentiParameter`、`SaveRegimeOutputs`、`CalPred`、`ResSummary`。

目的：明确 posterior draws 最终如何被整理成 regime 参数、输出表格和误差汇总。

## 7. 一句话阅读提示

看这套代码时，最容易误判的地方有 3 个：

1. `SplitTree` 不是普通树算法，它背后每个候选 split 都会重新跑模型。
2. `IdentiParameter` 不是重新估计，而是对已有 MCMC draws 做整理。
3. `SaveRegimeOutputs` 是导出层，不参与模型估计本身。

只要先把这 3 点抓住，后面逐个函数检查会顺很多。

## 8. 设计新实验时的维度约束

如果你后面要基于这份 bundle 设计别的实验，最容易混淆的是：哪些维度是代码里写死的，哪些是可以通过配置改的。

### 8.1 明确写死的部分

- 收益率因子个数固定是 `3`。
  - 代码里默认就是 `Level / Slope / Curvature` 三个 yield factors。
  - 这意味着 yield-state block 不是开放成任意维度的。
- regime 数目前只允许 `2` 或 `3`。
  - 配置解析和主运行入口都对 `target_regimes` 做了这个限制。

### 8.2 可以通过配置改变的部分

- `macro_vars`
- `macro_labels`
- `split_vars`
- `split_var_labels`
- `data_file`
- `split_file`
- `tau_months`

这些字段一旦变化，`BuildModelSpec` 会重新计算：

- `n_macro`
- `d = 3 + n_macro`
- `N = length(tau) + n_macro`
- `name_yields`

所以从代码结构上说，macro block 和观测维度不是完全写死的。

### 8.3 但这份公开 bundle 的安全使用范围

虽然 `macro_vars` 的长度在代码结构上可变，这份 bundle 实际上是围绕当前这组 `3` 个 macro 因子设计和验证的：

- `Output`
- `Inflation`
- `FEDFUNDS`

原因是：

- 默认模板 `DefaultTemplateBundle` 内置的 macro 状态名就是这 3 个。
- `CanonicalMacroKey` 也主要把变量归到这 3 类。
- 当前 shipped `init_package.json` 也是为这套维度准备的。

所以更准确的说法不是“代码只支持 3 个 macro”，而是：

- 代码结构上允许 macro 维度跟配置联动变化
- 但这份公开 bundle 的默认初值、默认模板和主结果路径是按 `3` 个 macro 因子组织的

### 8.4 后面如果你改实验，哪些地方要一起改

如果你只是改：

- `seed`
- `M / burnin / step`
- `cut_points`
- `prior_*`
- `marglik_*`
- `output_tag`

通常只改配置就够了。

如果你改的是下面这些结构性内容：

- `macro_vars`
- `split_vars`
- `data_file`
- `target_regimes`
- `tau_months`

那就不只是改配置，还要同步检查：

- `init_package.json` 的维度是否匹配
- merged 数据里观测列和 split 列是否匹配
- `name_yields` 是否仍然能在数据中找到
- regime 限制是否仍然满足当前代码只支持 `2/3 regimes`

一句话记忆：

- `yield factors = 固定 3`
- `regimes = 只允许 2 或 3`
- `tau = 可改`
- `macro_vars = 代码结构上可改，但当前 bundle 的默认安全路径是 3 个 macro`
