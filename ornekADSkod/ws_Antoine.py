import pyads
import time

# Connect to PLC

plc = pyads.Connection('169.254.108.133.1.1', pyads.PORT_TC3PLC1)
plc.open()

# Antoine Calculations

def get_antoine_coeffs_nist(T_C):
    T_K = T_C + 273.15
    coeffs = [
        [273, 303, 5.40221, 1838.675, -31.737],
        [303, 333, 5.20389, 1733.926, -39.485],
        [333, 343, 5.07680, 1659.793, -45.854],
        [343, 373, 5.08354, 1663.125, -45.622],
    ]

    for row in coeffs:
        if row[0] <= T_K <= row[1]:
            A, B, C = row[2], row[3], row[4]
            return A, B, C
    
    raise ValueError(f"No Antoine coefficients found for temperature {T_C}°C (or {T_K}K).")

omega_atomizer = 0.0

# Change Loop
last = None
counter = 0
while True:
    first_pressure = plc.read_by_name("GVL.Telemetry.S2_REAL", pyads.PLCTYPE_LREAL)
    counter = counter + 1
    if first_pressure != last and counter>=20:
        last = first_pressure
        
        # Dryer
        T_C1 = 4 
        A1, B1, C1 = get_antoine_coeffs_nist(T_C1)

        pressure_dryer = plc.read_by_name("GVL.Telemetry.S2_REAL", pyads.PLCTYPE_LREAL)
        pressure_dryer = (pressure_dryer + 0.92) * 100000 # relative to absolute, bar to Pa
        
        P_sat_dryer = 10 ** (A1 - B1 / (T_C1 + 273.15 + C1)) * 1e5  # Pa
        # print(P_sat_dryer)
        omega_dryer = 0.622 * P_sat_dryer / (pressure_dryer - P_sat_dryer)
        # print((pressure_dryer - P_sat_dryer))
        # To HMI
        # print(f"{omega_dryer} [g/kg]") # * 1000:.3f
        plc.write_by_name("GVL.Omega_Dryer", (omega_dryer * 1000.0),pyads.PLCTYPE_LREAL)

        mdot_dry_air = plc.read_by_name("GVL.Telemetry.S6_FB_REAL_FLOW", pyads.PLCTYPE_LREAL)
        
        # TO HMI
        mdot_vapor_inlet = omega_dryer * 1000 * mdot_dry_air # [g/s]
        plc.write_by_name("GVL.mDot_vapor_inlet", (mdot_vapor_inlet),pyads.PLCTYPE_LREAL)
        # WS Inlet

        T_C2 = plc.read_by_name("GVL.Telemetry.W_S3", pyads.PLCTYPE_LREAL)

        A2, B2, C2 = get_antoine_coeffs_nist(T_C2)

        pressure_ws_inlet = plc.read_by_name("GVL.Telemetry.W_S2_REAL", pyads.PLCTYPE_LREAL)

        pressure_ws_inlet = (pressure_ws_inlet + 0.92) * 100000 # relative to absolute bar to Pa

        P_sat_ws_inlet = (10 ** (A2 - B2 / (T_C2 + 273.15 + C2)) )* 1e5  # Pa

        w_s1_humidity = plc.read_by_name("GVL.Telemetry.W_S1_REAL",pyads.PLCTYPE_LREAL) # % Value
        
        w_s1_humidity = w_s1_humidity / 100.0 # /%
        
        omega_ws_inlet = 0.622 * P_sat_ws_inlet * w_s1_humidity / (pressure_ws_inlet - P_sat_ws_inlet * w_s1_humidity)
        # TODO : New
        omega_ws_inlet_rh1 = 0.622 * P_sat_ws_inlet / (pressure_ws_inlet - P_sat_ws_inlet)

        plc.write_by_name("GVL.Omega_WS_Inlet_rh1", (omega_ws_inlet_rh1 * 1000.0),pyads.PLCTYPE_LREAL)

        
        print(omega_ws_inlet_rh1*1000)

        # To HMI
        
        # print(f"{omega_ws_inlet * 1000:.3f} [g/kg]") #TODO: change these Atomizer inlet
        plc.write_by_name("GVL.Omega_WS_Inlet", (omega_ws_inlet * 1000.0),pyads.PLCTYPE_LREAL)

        mdot_dry_air = plc.read_by_name("GVL.Telemetry.S6_FB_REAL_FLOW", pyads.PLCTYPE_LREAL)

        # To HMI

        mdot_ws_inlet = omega_ws_inlet * 1000 * mdot_dry_air # [g/s]
        plc.write_by_name("GVL.mDot_ws_inlet", (mdot_ws_inlet),pyads.PLCTYPE_LREAL)

        mdot_ws_inlet_rh1 = omega_ws_inlet_rh1 * 1000 * mdot_dry_air # [g/s]

        plc.write_by_name("GVL.mDot_ws_inlet_rh1", (mdot_ws_inlet_rh1),pyads.PLCTYPE_LREAL)



        # Mass Flow Calc

        mdot_air = plc.read_by_name("GVL.Telemetry.S6_FB_REAL_FLOW", pyads.PLCTYPE_LREAL)
        mdot_water = plc.read_by_name("GVL.Telemetry.S37_FB_REAL_FLOW", pyads.PLCTYPE_LREAL)
        # print(mdot_water)
        try:
            #To HMI
            omega_atomizer = mdot_water / ( mdot_air * 1000)
            plc.write_by_name("GVL.Omega_Atomizer", (omega_atomizer * 1000),pyads.PLCTYPE_LREAL)
        except ZeroDivisionError:
            print("No AIR FLOW")

        # W-V1 Outlet
        T_C3 = plc.read_by_name("GVL.Telemetry.W_S6_REAL_TEMP", pyads.PLCTYPE_LREAL)

        A3, B3, C3 = get_antoine_coeffs_nist(T_C3)

        pressure_w_s6_outlet = 91192.5; # % Pa (0.9 atm)

        P_sat_w_s6_outlet = 10 ** (A3 - B3 / (T_C3 + 273.15 + C3)) * 1e5  # Pa
        
        #W_S6 Value for relative humidity

        rh_w_s6_outlet_sensor = plc.read_by_name("GVL.Telemetry.W_S6_REAL", pyads.PLCTYPE_LREAL) # % Value
        rh_w_s6_outlet_sensor = rh_w_s6_outlet_sensor / 100.0 # /%

        omega_w_s6_outlet_sensor = 0.622 * P_sat_w_s6_outlet * rh_w_s6_outlet_sensor / (pressure_w_s6_outlet - P_sat_w_s6_outlet * rh_w_s6_outlet_sensor)

        # print(omega_w_s6_outlet_sensor)

        # TO HMI
        # print(f"{omega_wv1_outlet_sensor * 1000:.3f} [g/kg]")
        plc.write_by_name("GVL.Omega_wv1_Outlet_Sensor", (omega_w_s6_outlet_sensor * 1000.0),pyads.PLCTYPE_LREAL)


        omega_w_s6_outlet_calculated = omega_atomizer + omega_dryer # Actual

        # TO HMI
        # print(f"{omega_wv1_outlet_calculated * 1000:.3f} [g/kg]")
        plc.write_by_name("GVL.Omega_wv1_Outlet_Calculated", (omega_w_s6_outlet_calculated * 1000.0),pyads.PLCTYPE_LREAL)

        rh_wv1_outlet_calculated = (omega_w_s6_outlet_calculated * pressure_w_s6_outlet) / (P_sat_w_s6_outlet * (omega_w_s6_outlet_calculated + 0.622))

        # TO HMI
        # print(f"{rh_wv1_outlet_calculated*100:.3f} %")
        plc.write_by_name("GVL.RH_wv1_Outlet_Calculated", (rh_wv1_outlet_calculated*100.0),pyads.PLCTYPE_LREAL)

        
        # plc.write_by_name("GVL.WS_IN_W", (omega_wv1_outlet_sensor * 1000),pyads.PLCTYPE_LREAL)
        # plc.write_by_name("GVL.WS_IN_Mdot_Vapor", ws_in_mdot_vapor,pyads.PLCTYPE_LREAL)
        print("Running")

        counter = 0



"""
GVL.Telemetry.S2_REAL # DONE
GVL.Telemetry.W_S2_REAL
GVL.Telemetry.W_S3
GVL.Telemetry.S37_FB_REAL_FLOW
GVL.Telemetry.W_S6_MA # Temp
GVL.Telemetry.W_S6_REAL

Telemetry.S6_FB_REAL_FLOW
"""
