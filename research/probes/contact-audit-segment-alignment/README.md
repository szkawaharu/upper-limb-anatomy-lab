# Segmented contact alignment guard

Research testing only. Use one absolute frame index to obtain both mesh endpoints and the corresponding calibrated rig interval. The receipt records the absolute pair and position-byte digest. Full contact, volume and release checks remain separate.

Run `python -m unittest -v test_contact_segment_alignment` with NumPy installed. The regression test uses numerically distinct frames and a non-zero start, so replaying the start of the geometry while advancing the pose must fail. See `docs/validation/v077/trap-segmented-contact-index-correction-inventory-2026-12-17.json` for the pending historical revalidation.
