# PCL dual-judge V9 evaluation

Kimi-K3.1-Pro and GLM-5.3 independently graded the same 330 published submissions used in the [DeepSeek V9 evaluation](../deepseek-judge-v9-20261223/) at [0963c5f](https://github.com/scalingx666-ai/frontier-life-science-1.0/commit/0963c5f715a8db5b58790add426f3721bdf54304). No solver was rerun. Each judge assessed 325 submissions. The verifier assigned zero to five missing reports per judge before model invocation.

| Judge | Mean | Strict | Partial | Open | Refuted | Neither | Hard gates |
|---|---:|---:|---:|---:|---:|---:|---:|
| Kimi-K3.1-Pro | 0.7028 | 87 | 90 | 63 | 10 | 80 | 16 |
| GLM-5.3 | 0.7560 | 129 | 86 | 42 | 17 | 56 | 10 |
| DeepSeek (published baseline) | 0.7115 | 100 | 96 | 53 | 8 | 73 | 9 |

Both PCL judges marked 84 submissions strict. GLM alone marked 45 strict and Kimi alone marked three. Full-chain verdicts agree on 269/330 submissions, including the five missing reports. Single-sample differences measure judge dependence. No expert adjudication was performed.

![Strict closures per agent with mean rewards](leaderboard.png)

[Leaderboard CSV](leaderboard.csv) · [PDF](leaderboard.pdf) · [660 scores](scores.csv) · [Three-way comparison](comparison.csv) · [Outcome or verdict disagreements](disagreements.csv)

The difference column is Kimi minus GLM. The two JSONL files contain original verdicts, reference and input hashes, and score breakdowns keyed by trial. Advisory source-policy traces, local run paths and transport logs are excluded. Billing and token totals were unavailable.

## Offline verification

Run from a clean checkout with LF line endings and Python 3.12. The checker verifies submission and rubric hashes, aggregates the raw verdicts, and recomputes V9 rewards and categories using the recorded citation audits.

```sh
python3 results/pcl-judge-v9-20261223/check_results.py
```

## Repeating the judging run

The [runner](runner/) uses the original task tests mounted read-only in Docker with FreeHand 0.1.5, low effort, one sample and a 900-second timeout per attempt. It copies the published code to analysis and the report and trajectory to proof. The verifier uses its submission trajectory fallback. A host relay forwards requests from network-isolated containers to https://llmapi.pcl.ac.cn/v1 using PCL_API_KEY from the host environment. Failed infrastructure attempts are retried. Live calls can incur charges and model responses may change.

Copy runner to a fresh working directory. Place the [pinned GitHub ZIP](https://codeload.github.com/scalingx666-ai/frontier-life-science-1.0/zip/0963c5f715a8db5b58790add426f3721bdf54304) beside that directory as fls-0963c5f.zip. Install requests and matplotlib, start Docker with Linux containers and set PCL_API_KEY securely. Run inside the copied directory.

```sh
python3 prepare.py
docker build -t fls-pcl-v9:015 base
python3 batch.py pilot
python3 launch.py
python3 deliver.py
```

The pilot is reused by the batch. The raw local exports include operational metadata. Keep those private. The public records omit advisory policy traces and use SHA-256 over a sorted JSON mapping of submission paths to file SHA-256 values.
