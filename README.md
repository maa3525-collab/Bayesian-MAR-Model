# Bayesian-MAR-Model
Efficient Bayesian Group Selection for Matrix Autoregressive Models
# Efficient Bayesian Group Selection for Matrix Autoregressive Models

# 矩陣自迴歸模型的高效貝氏群組選擇

Author: 馬翌翔  
National Tsing Hua University  
Institute of Statistics and Data Science

## Project Files

- [專案簡報 Presentation](Slides/論文簡報.pdf)
- [完整論文 Full Report](Report/碩士論文.pdf)
- [完整程式碼 Source Code](Code/)

## 1. Research Background

傳統多變量時間序列模型 VAR 在高維度資料下，
容易產生參數數量過多及模型解釋困難的問題。

本研究透過矩陣自迴歸模型 MAR 與貝氏群組選擇方法，
降低模型維度並提升預測能力及模型解釋性。

## 2. Challenges and Solutions

| 遇到的問題 | 解決方法 |
|---|---|
| VAR 參數數量過多 | Matrix Autoregressive Model |
| 模型仍存在冗餘參數 | Spike-and-Slab Prior |
| 個別係數難以解釋 | Bayesian Group Selection |
| 計算效率問題 | EMGS Algorithm |

## 3. Methodology

- Matrix Autoregressive Model
- Bayesian Group Selection
- Spike-and-Slab Prior
- MCMC
- EMGS

## 4. Results

### Simulation Study

| Method | Micro F1-score | MSFE |
|---|---:|---:|
| Component-wise | 0.62 | 0.91 |
| Group-wise | 0.95 | 0.84 |

### Real Data Analysis

使用 OECD 17 個國家及 7 項經濟指標進行分析。

- MSFE 降低約 10.9%
- RMSE 降低約 5.6%


## 5. Tools

- R
- Bayesian Statistics
- Time Series Analysis
- Statistical Modeling
