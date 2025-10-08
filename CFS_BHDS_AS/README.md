# CFS_BHDS_AS
Curve Fitting Software Based on High-Dimensional Search and Azimuth Statistics  

**Developer**: RanFuKu  
**Contact**: shixiu_yakuchi0324@qq.com  
**Version**: 20251001

## Purpose  
Dynamic modeling and parameter optimization of biological systems based on wet experimental data

## 📦 Directory Structure
```
CFS_BHDS_AS/
├── CFS_BHDS_AS.Rdata      # Main system (starts upon execution)
├── ODE files/             # Model ODEs and default parameters
├── Exp files/             # Directory for experimental data input
└── MODEL/                 # Model structure diagrams or descriptions
```

## 🚀 Quick Start
1. Open **CFS_BHDS_AS.Rproj** (in RStudio)
2. Enter and run the following code in the console (press `ctrl + Enter`):
   ```r
   load("CFS_BHDS_AS.Rdata")
   CFS_BHDS_AS()
   ```
3. Follow the prompts to input experimental time points, variable names, and measured values
4. Results will be automatically saved to the **PBPP_RESULT/** directory

## ℹ️ Tips

- Each run of CFS_BHDS_AS will attempt to reduce the total absolute error ratio between predicted values and measured values to below the set threshold (BestTRD) before completing execution.

- Each run of SEM IS PDP will attempt to correct errors until the total absolute error ratio is minimized as much as possible. When the message **ℹ️⚠➡️🛑** is displayed, it will attempt to complete the run (however, the fitting results of the parameters and initial state input in this run can no longer be used for further learning of Exp.xlsx, and the predicted curve can only reflect the trend of change—its numerical reference value is unstable. Please adjust the ODE files, delete PBPP_RESULT, and restart SEM IS PDP). If it fails, **❌🔁** will be displayed and the analysis will restart. To terminate the run, press the `Esc` key.

- If the parameters and initial state in the imported ODE Files are scientifically valid, the success rate of CFS_BHDS_AS operation is extremely high, and the predicted curve will have sufficient reference value.

- If the parameters and initial state in the imported ODE Files are normalized (random numbers between 0 and 1), CFS_BHDS_AS will attempt to fit to the limit (e.g., terminate when the total absolute error ratio reaches 0.2).

- If you want to use other ODE Files, please save the current PBPP_RESULT to another location and clear the original PBPP_RESULT directory.

## ⚠️ Warnings

1. **Model Consistency**: Files stored in Exp files and ODE files must be consistent in terms of system logic. For example, if the biological curve you measured includes a lag phase and a decline phase, the model equations must also include equations for the lag phase and decline phase—otherwise, the running results will be invalid or even cause errors.

2. **Numerical Limitations**: The numerical calculation of files in Exp files is limited by the computer itself. The run may fail (with the message **ℹ️🔍🔁🔜** displayed continuously) if some calculation results are too large or too small. In case of errors or an error loop caused by this situation:
   - Press the `Esc` key to exit
   - Adjust the ODE files
   - Delete PBPP_RESULT
   - Restart CFS_BHDS_AS
   
   Alternative quantitative methods can be used (e.g., replacing the OD600 measurement method for bacterial concentration with the CFU counting method, or introducing correct dimensional conversion into the model equations). Although this system supports the analysis of dimensionless model equations, the obtained equation parameters and initial states will also be dimensionless—they are valid for the data in Exp.xlsx but only have relative reference value for other experimental measurements.

3. **Workspace Saving**: When exiting the system, if a window pops up asking "Do you want to save the workspace image?", click the **Cancel** button.

4. **Data Points**: If the total number of time points corresponding to the number of data records in Exp.xlsx is less than 48, convergence may not be achieved. If the total number of time points is greater than 240, it will be easier to achieve convergence and obtain good results.

5. **Repeated Learning**: The CFS_BHDS_AS system can repeatedly learn the same Exp.xlsx file. Each additional learning iteration reduces analysis time and improves fitting performance. However, different model parameters and initial states will change the shape of predicted curves (except for those with the same name as the measured items). Therefore, before importing ODE files, please first try to run the model itself to avoid the impact of formatting operations in the system.

6. **Plotting Time**: Drawing the surface plot of iterative optimization prediction results requires a certain amount of time, and opening the plot also takes time.

7. **Data Sufficiency**: The system will attempt to simulate all data in Exp.xlsx. More data points increase the likelihood of successful analysis. If only one or two data points are provided, the parameters adjusted by the system may become excessively large or small due to insufficient experimental data constraints, resulting in prolonged calculation time or repeated "❌🔁 Retrying..." prompts. In this case:
   - Adjust the ODE files
   - Delete PBPP_RESULT
   - Restart CFS_BHDS_AS

8. **BestTRD Settings**: As BestTRD (Total Absolute Error Ratio Acceptance Threshold) decreases, the search time increases. An efficient approach is to observe the changes when BestTRD is set to 0.06, 0.05, and 0.04. Setting BestTRD to 0.03 will double the time consumption—though this is feasible if time is sufficient. Relatively speaking, you may try exploring the change range between 0.04 and 0.039. In fact, the time difference between exploring 0.04 to 0.03 and 0.03 to 0.02 is not significant.

9. **Data Backup**: To back up learning data, simply save PBPP_RESULT to another location. When needed, place it back in the original path and restart CFS_BHDS_AS.

10. **Performance Consideration**: The time consumption of CFS_BHDS_AS is closely related to the complexity and richness of the input ODE files and Exp.xlsx. For example, for a 15-state-variable ODE model of dual-bacteria interaction, fitting the data of a certain bacterial concentration (measured at 0 ~ 480 time points) and reducing the total absolute error ratio from 0.99 to below BestTRD = 0.05 takes only 5 minutes.

## 📧 Technical Support  
For any questions, please contact: shixiu_yakuchi0324@qq.com
