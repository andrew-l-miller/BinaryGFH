# Matched PN injection campaign

The legacy ungated Newtonian production driver is unchanged by default.
Explicit PN_order=0 requests the band-limited control; PN_order=3.5 requests
strictly truncated nonspinning TaylorT3 with leading-order quadrupolar amplitude.
Both preserve the full analysis band, original window and Newtonian search
and follow-up templates. The PN truth is fit to a nearby Newtonian track only
for identifying recovery, not for injecting or choosing the FU template.
The generic PyHough provider_cbc now uses the same strictly truncated
frequency model; its existing constant-amplitude contract is retained.

Run MATLAB commands in the archived, corrected o4-pbh-cw reference checkout.
Run Python commands from BinaryGFH with matching SFDB/science paths configured.
Copy authorized reference products under validation/matlab/fixtures, or pass
explicit --reference and --reference-dir paths. Python writes to results/validation.

1. MATLAB: ex_pbh_pn_physics_reference()
2. Python: python -m binarygfh.validate_pn physics
3. MATLAB: ex_pbh_pn_production_references(1)
4. Python: python -m binarygfh.validate_pn production --q 1 --settings settings.json

The second pair runs actual coarse/coincidence/injection/FU drivers with the same
MATLAB-generated source catalogue, checking all recovery masks, candidate
records and volume estimates. It deliberately uses Mc=0.07, a two-injection
batch at GPS 1368983715 and dmax=100 kpc. It tests a physically safe reference
window. Change q in both calls to test another mass ratio. Reference/output
directories are per q and PN order; archive previous results before reruns.
Large generated references should remain out of Git.

For new campaigns using a shared source catalogue, set PN_order (0 or 3.5)
and q in the injection CLI settings, or pass those keywords to the Python
driver. If omitted, the driver's model is taken from the saved catalogue;
bounded source metadata are independently initialized. Different order or
mass ratio settings must use separate output directories. The caller supplies
the population draws and the SFDB path; this port does not introduce a new
random catalogue sampler.

Follow-up band policy: keep the original start and phase/residual reference
epochs. Clip the trailing window at the upper search-band exit of the
Newtonian heterodyne template, rounded down to a half-SFT hop only when
clipping is necessary. Retain only complete SFTs within that window.
Recompute grid spacing, counts, background and CR on that data. Reject a
template only if no complete SFT fits, too few peaks remain, or the final
coalescence guard fails. Other uncertainty-grid templates remain eligible.
Coarse search and injection-validity accounting are unchanged. Existing FU
references (even for unclipped windows) must be regenerated because legacy
overlap beyond the requested end is no longer included. Full 3.5PN injections
still use the strictly truncated frequency model.
