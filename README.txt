当前主函数工程包
================

主入口：
  runSelectedScenarios

该文件夹包含 runSelectedScenarios 及其完整依赖。当前共 10 个 MATLAB 文件：
  runSelectedScenarios      批量主入口
  run_MUSIC_TwoPeople       单个 BIN 文件处理
  batchExperiments          三类批量对比：algorithm/full/vital
  calibrationTools          阵列、批量阵列和生命体征校准
  diagnosticsTools          批量绘图、单文件诊断、相位诊断和谱对比
  radarData                 BIN 读取和距离 FFT
  spatialProcessing         MUSIC、CBF、MVDR/Capon、OMP 空间处理
  vitalSignProcessing       呼吸率和心率估计
  csvReferenceVitalRates    ECG/PCG 独立参考值
  tailHadamard*              尾部优化

运行方式：
1. 将 MATLAB 当前文件夹切换到本文件夹；
2. 运行：
     runSelectedScenarios

其他功能通过统一入口调用：
  batchExperiments('algorithm', files, meta, outputDir)
  batchExperiments('full', files, meta, outputDir)
  batchExperiments('vital', files, meta, outputDir)
  calibrationTools('array', ...)
  calibrationTools('arraybatch', ...)
  calibrationTools('vital', ...)
  diagnosticsTools('single', result)
  diagnosticsTools('batch', csvFile, outputDir)
  diagnosticsTools('phase', binFiles, outputFile)
  diagnosticsTools('spectra', X, p, sourceNum, ompSourceNum)

阵列幅度校准验证
  validateAmplitudeCalibrationBatch

该副本的阵列校准使用 Position2 的 3 GHz trial 1-3 作为独立校准记录，
联合估计 12 个通道的复增益。由于双目标校准记录不能可靠区分硬件固定相位
和阵元坐标/通道顺序误差，主处理只应用跨记录稳定的幅度校正，复数相位拟合
仅保存为诊断量，不参与 MUSIC。验证结果保存到上一级目录的
arrayCalibrationRepresentative 文件夹。

批处理结果默认保存到上一级 MUSIC_TwoPeople_Processing 文件夹。
旧版独立示例 Main_MUSIC_TwoPeople.m 仍保留在工程上一级目录，未与当前主流程混用。
