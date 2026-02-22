from brian2 import *
import matplotlib.pyplot as plt
import numpy as np

prefs.codegen.target = 'numpy'


N = 1
tau_m = 10*ms
v_r = 0*mV
v_th = 15*mV
I_c = 20*mV


eqs = '''
dv/dt = -(v-I)/tau_m : volt
I : volt
'''

lif = NeuronGroup(N, model=eqs, threshold='v>v_th', reset='v=v_r')
lif.v = v_r + 0*mV*np.random.rand(len(lif))
lif.I = I_c

spikes = SpikeMonitor(lif)
v_trace = StateMonitor(lif, 'v', record=True)


run(0.1*second)

plt.figure(1)
plt.plot(v_trace.t/ms, v_trace.v[0]/mV)  # <-- fix here
plt.xlabel('Time (ms)', fontsize=14)
plt.ylabel('v (mV)', fontsize=14)
plt.yticks([0,4,8,12,16])
plt.title('LIF Neuron Voltage Trace')
plt.show()


delta_abs = 5
tau_m_val = 10
v_th_val = 15
Is = np.linspace(0.1, 50, 500)  # avoid zero to prevent division by zero


Is_valid = Is[Is > v_th_val]


f1 = 1.0 / (tau_m_val * np.log(Is_valid/(Is_valid - v_th_val)))
f2 = 1.0 / (delta_abs + tau_m_val * np.log(Is_valid/(Is_valid - v_th_val)))


plt.figure(2)
plt.plot(Is_valid, f1, 'k-', label='No refractory period')
plt.plot(Is_valid, f2, 'k--', label='With refractory period')
plt.axvline(I_c/mV, color='r', linestyle='-', label='Simulation I')
plt.xlabel('Input current I (mV)', fontsize=14)
plt.ylabel('Firing rate (Hz)', fontsize=14)
plt.yticks([0,0.1,0.2,0.3])
plt.title('LIF Neuron Firing Rate')
plt.legend()
plt.show()
