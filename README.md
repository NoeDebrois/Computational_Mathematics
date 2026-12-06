# Computational Finance (Politecnico di Milano, 2024/2025)

My work for the *Computational Finance* course of the MSc in Mathematical Engineering (Quantitative Finance),
Politecnico di Milano: simulation of Lévy and stochastic volatility processes, Fourier and convolution pricing,
Monte Carlo with variance reduction, finite differences for PDEs and PIDEs, plus the Portfolio Management and
Energy Commodities modules.

> **Pricing library:** the option pricing code I built during this course (Carr–Madan, CONV, Monte Carlo and
> PDE/PIDE under Black–Scholes, Merton, Kou, NIG and VG, with a price validation table) now has its own repository:
> **[Levy-Option-Pricing-Matlab](https://github.com/NoeDebrois/Levy-Option-Pricing-Matlab)**.

<p align="center">
    <img src="./Summary.png" alt="Course summary" width="800"/>
</p>

## Content

| Folder | What's inside |
|:--|:--|
| `Lectures/Main Course/Lecture 01 - Unrealistic B&S` | Two ways to show why Black–Scholes is unrealistic and why richer models are needed |
| `Lectures/Main Course/Lecture 04 - Merton & Kou Models` | Simulation of jump times, Merton and Kou models |
| `Lectures/Main Course/Lecture 07 - Carr Madan (CM)` | Carr–Madan pricing and calibration of σ on market data |
| `Lectures/Main Course/Lecture 08 - Monte Carlo`, `Lecture 09 - Monte Carlo, bis` | Monte Carlo pricing of European and path-dependent options with variance reduction |
| `Lectures/Main Course/Lecture 10 - FFT` | Convolution (CONV) method for path-dependent options |
| `Lectures/Main Course/Lecture 10 - MC American` | American options by Monte Carlo (Longstaff–Schwartz) |
| `Lectures/Main Course/Lecture 11 - 12 - PDE BS` | Finite differences on the Black–Scholes PDE: explicit, implicit Euler, θ-method |
| `Lectures/Main Course/Lecture 13 - 14 - PDE AM & PIDE` | American options (PSOR) and PIDEs for Lévy models |
| `Lectures/Main Course/Lecture 15 - 2DPDE` | Two-dimensional PDEs, with and without correlation |
| `Lectures/Main Course/Lecture 16 - Heston` | Heston model: Euler and Andersen QE schemes, CIR simulation |
| `Lectures/Financial Engineering` | Financial Engineering lab on option pricing methods |
| `Lectures/Portfolio Management` | Portfolio Management module; group assignment on efficient frontiers, resampling and Black–Litterman (report in `ASSIGNMENT/`) |
| `Lectures/Commodities` | Energy Commodities module; group assignment (report in `ASSIGNMENT/`) |
| `Theory` | My handwritten notes: Lévy processes, FFT, PDEs, stochastic volatility |
| `Simulation PDFs` | Simulation algorithms for jump diffusions, VG and NIG (annotated) |

## Portfolio Management, Ginevra Angelini

### Returns :
- Total return : $H_{t,\tau} = \frac{P_t}{P_{t-\tau}}$ : $invariant$ in the equity market ;
- Linear return : $L_{t,\tau} = \frac{P_t}{P_{t-\tau}} - 1$ ;
- Compounded return : $C_{t,\tau} = ln(\frac{P_t}{P_{t-\tau}})$.

### Estimators :
Imagine our invariants $X_t$ are distributed following $N(\mu, \Sigma)$.
- The location estimator is the sample mean : $\hat \mu [ i_T ] = \frac{1}{T} \sum_{t=1}^{T} x_t$ ;
- The dispersion estimator is the sample covariance matrix : $\hat \Sigma [i_T] = \frac{1}{T} \sum_{t=1}^{T} (x_t - \hat \mu)(x_t - \hat \mu)'$.

### Evaluating allocations :
- The allocation (the nb of units bought for each securities) is represented by the N-dimensional vector $\alpha$ ;
- At the time of investment decision, the value of the portfolio is : $w_T(\alpha) = \alpha'p_T$ ;
- At the investment horizon $\tau$, the portfolio is a one-dimensional random variable : $W_{T+\tau}(\alpha) = \alpha'P_{T+\tau}$ ;
- The investor has one or more $objectives$ $\Psi$, namely quantities that the investor perceives as beneficial and therefore desires in the largest possible amounts. For example, it can be the absolute wealth : $\Psi_\alpha = W_{T+\tau}$.

### Index of satisfaction :
- We can summarize all the features of a given allocation $\alpha$ into one single number $S$ that indicates the respective degree of satisfaction : $\alpha \rightarrow S(\alpha)$. See the properties, slide $35/57$ in lecture $1$.
- See the notion of expected utility.

### Building strategies :
- A strategy is a set of investment choices based on a determined information set $I_t$, function of the information set : $S(t) = f(I(t))$ ;
- Let's assume $N$ is the number of possible investment assets, a single choice could be defined as a signal $s_t^i$ : $S(t) = (s^1_t, s^2_t, ..., s^N_t)$ ;
- Equity curve : $X_\tau = \Pi_{t=1}^\tau (1+\sum_{i=1}^Ns^i_{t-1}r^i_t)$ ;
- Annual return : $AnnRet = (\frac{X_T}{X_0})^{T/250} - 1$ ;
- Annual volatility : $AnnVol = std(\frac{X_t}{X_{t-1}}-1)$ ;
- Maximum drawback : $DD = min\{\frac{X_t}{X_{max}} - 1 : t = 1, ..., T \}$ ;
- Sharpe ratio : $Sharpe = \frac{AnnRet - RiskFree}{AnnVol}$ : how much extra return you receive for the extra volatility you endure for holding a riskier asset ;
- Calmar ratio : $Calmar = \frac{AnnRet - RiskFree}{MaxDD}$ : like Sharpe, but instead of using volatility to assess risk, it uses the maximum drawback.
