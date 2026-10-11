# v1.3.0 兼容启动目录

此目录统一启动仓库根目录的 `DESeq2_shinyApp_v1.3.0.r`。

```r
shiny::runApp("rnaseq-shiny-app")
```

`app.R` 和 Shiny 的 `global.R` / `ui.R` / `server.R` 加载方式都复用同一实现。
依赖安装、输入要求及当前功能请查看[仓库主说明](../README.md)，版本更新见[更新日志](../CHANGELOG.md)。

原有入口及说明文件保留于 `legacy/`。原有 `R/`、`modules/`、`config/`、示例数据和 `renv.lock` 保留为历史资料，当前入口不加载这些模块，历史依赖锁文件不代表 v1.3.0 的环境。
