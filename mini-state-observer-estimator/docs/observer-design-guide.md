# Observer Design Guide

## Design Process

### 1. Check Observability
```c
bool observable = ss_is_observable(ss);
```
Observability matrix: O = [C; CA; CA^2; ...; CA^(n-1)]

### 2. Choose Observer Poles
- Continuous: real part 2-10x more negative than controller poles
- Discrete: magnitude 0.2-0.5x of controller poles
- Trade-off: faster poles = better tracking but more noise sensitivity

### 3. Compute Observer Gain
```c
luenberger_design_scalar(obs, speed);
// or specify poles directly:
double poles[] = {-5, -6};
luenberger_design_pole_placement(obs, poles, 2);
```

### 4. Simulate and Validate
```c
luenberger_update_continuous(obs, u, y, dt);
double error = luenberger_error_norm(obs, x_true);
```

## Kalman Filter Tuning

### Process Noise Q
- Larger Q = faster convergence, more noise sensitivity
- Diagonal entries: expected variance of each state disturbance

### Measurement Noise R
- Larger R = slower convergence, less noise sensitivity
- Based on sensor specifications

### Initial Covariance P0
- Large P0 = fast initial convergence
- Small P0 = slow but stable start

## Performance Metrics

| Metric | Formula | Target |
|--------|---------|--------|
| RMSE | sqrt(mean((x_true - x_est)^2)) | Minimize |
| Convergence | Time to < 5% initial error | Minimize |
| Overshoot | max_error / initial_error | < 2 |

## Common Issues

1. **Observer not converging**: Check observability, pole placement
2. **Large steady-state error**: Model mismatch, increase observer gain
3. **Noise amplification**: Reduce observer poles, increase R in Kalman filter
