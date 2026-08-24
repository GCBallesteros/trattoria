import trattoria
import numpy
import matplotlib.pyplot as plt

if __name__ == "__main__":
    '''
    Given two numpy arrays, timestamps (in unit ps) and channel,
    the following code snippet would produce time trace and the
    corresponding g2 histogram.
    '''
    data = trattoria.ArrayTTTR(timestamps,channel)
    timetrace_resolution_s = 1
    time_tag_channels = [1, 4]
    params1 = trattoria.TimeTraceParameters(
    resolution=timetrace_resolution_s,
    channel=time_tag_channels[0],
    )

    params2 = trattoria.TimeTraceParameters(
        resolution=1,   # seconds = 100 ms bins
        channel=time_tag_channels[-1],
    )

    tt_res_1 = data.timetrace(params1)
    tt_res_2 = data.timetrace(params2)

    res_ps = 200
    windows_ns = 10000
    g2_params = trattoria.G2Parameters(
        channel_1=1,
        channel_2=4,
        correlation_window=windows_ns*1e-9,
        resolution=res_ps*1e-12,
        record_ranges=None,
    )

    result = data.g2(
        g2_params,
        mode="symmetric",
    )
    f = plt.figure(figsize=(12.5,4))
    ax  = f.add_subplot(131)
    ax.plot(
        tt_res_1.t,
        tt_res_1.tt / params1.resolution,
    )

    ax.plot(
        tt_res_2.t,
        tt_res_2.tt / params2.resolution,
    )

    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Count rate (Hz)")

    ax  = f.add_subplot(132)
    offset = 0
    norm = result.g2[-500:].mean()
    ax.plot(
        result.t * 1e9 - offset,
        result.g2/norm,
    )

    ax.set_xlabel(r"$\tau$ (ns)")
    ax.set_ylabel("Coincidences")
    ax.set_xlim(-100,100)
    ax.set_ylim(bottom=0)

    ax  = f.add_subplot(133)
    ax.plot(
        result.t * 1e9 - offset,
        result.g2/norm,
    )
    ax.set_ylim(bottom=0)
    ax.set_xlabel(r"$\tau$ (ns)")
    ax.set_ylabel("Coincidences")
    ax.set_xscale('log')