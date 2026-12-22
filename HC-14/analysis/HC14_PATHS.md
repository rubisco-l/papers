# HC-14 数据路径配置

从项目根目录启动分析前，运行 `source analysis/hc14_paths.env`，为当前终端设置 `HC14_DATA_ROOT`、`HC14_ARCHIVE` 和 `HC14_INFO_ROOT`。`HC14_ARCHIVE` 沿用旧变量名，现指向已解压的 `AllRats-Variables/` 目录；相关流程也兼容原始压缩包。从该终端启动的 MATLAB 和 Python 进程会继承这些环境变量。更换数据盘或信息目录时只需修改 `hc14_paths.env`。

部分 Python 入口要求显式参数：使用 `--data-root "$HC14_DATA_ROOT"` 或 `--archive "$HC14_ARCHIVE"`，具体以各脚本帮助信息为准。

`HC14_INFO_ROOT` 指向本机 `Rat_09/hc-14` 信息目录的父目录，其中包含 `Rat08-Info/`、`Rat10-Info/` 和 `Rat11-Info/`；它与外接盘上的数据根目录是两个位置。Rat10 的 session 清单及 BLA、HPC 映射文件的 SHA-256 与已有分析记录一致。新数据盘中 Rat08 信息位于 `Rat08/Rat08-Info/`，而 `Rat10/Rat10-Info.tar.gz` 是空目录。各分析仍可能需要 Buzcode、selector、输出目录和其他输入；请按对应流程 README 配置。已有历史运行记录中的原路径保留作来源记录。
