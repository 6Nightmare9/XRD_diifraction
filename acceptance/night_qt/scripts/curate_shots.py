import os
import shutil

SH = '/workspace/wt_n_qt/acceptance/night_qt/screenshots'

rename = {
 '01_start_srw': '01_item3_00_window_start_srw',
 '05_item1_drop3': '01_item1_01_drop_3_measurements_summary',
 '09_item1_mixed': '01_item1_02_broken_file_and_duplicate',
 '06_item1_queue': '01_item1_03_import_queue_two_profiles',
 '07_item1_queue_click': '01_item1_04_queue_item_selected_but_sample_not_switched',
 '03_item1_after_drop': '01_item1_05_single_file_drop',
 '12_item2_cif_import': '02_item2_01_cif_import_summary_5_ok_1_err_1_dup',
 '35_cif_import4': '02_item2_02_cif_import_4_structures',
 '34_item2_reimport': '02_item2_03_reimport_same_cifs_after_restart',
 '32_pool_combo_open': '02_item2_04_imported_structures_in_candidate_pool',
 '92_cif_dir_import': '02_item2_05_import_directory_58_cif',
 '95_after_cifdir': '02_item2_06_import_summary_dialog_taller_than_screen',
 '43_background_computed': '03_item3_01_background_computed',
 '45_anchor_added': '03_item3_02_spline_anchor_added',
 '47_anchor_dragged': '03_item3_03_spline_anchor_moved',
 '48_subtract': '03_item3_04_background_subtracted',
 '50_fwhm_changed': '03_item3_05_fwhm_changed_0p2500',
 '54_undo_click': '03_item3_06_undo_after_fwhm_edit',
 '55_after_undo_peaks': '03_item3_07_undo_reverted_fwhm_side_effect',
 '59_check_fwhm': '03_item3_08_undo_reports_nothing_to_undo',
 '69_doublet_ratio060': '03_item3_09_cu_doublet_ratio_0p60',
 '71_eval_running': '03_item3_10_candidates_evaluated',
 '72_cand_selected': '03_item3_11_candidate_selected',
 '73_add_phase': '03_item3_12_phase_added_and_refined',
 '84_refine_status2': '03_item3_13_refine_status_rp_rwp',
 '85_export_dialog': '03_item3_14_export_dialog',
 '91_save_project': '04_item4_00_save_project_dialog',
 '98_rankall_started': '04_item4_01_rank_all_started',
 '103_project_loaded_during_task': '04_item4_02_project_loaded_while_ranking',
 '104_task_finished_after_switch': '04_item4_03_candidates_applied_after_switch',
 '42_actions': '05_item5_01_actions_group_buttons_blank',
 '80_tmp': '05_item5_02_actions_group_buttons_after_relayout',
 '105_1280x800': '05_item5_03_window_1280x800',
 '106_scale2': '05_item5_04_qt_scale_factor_2',
 '02_drag_source': '00_helper_drag_source_window',
}

for old, new in rename.items():
    src = os.path.join(SH, old + '.png')
    if os.path.exists(src):
        shutil.move(src, os.path.join(SH, new + '.png'))

keep = set(rename.values())
removed = 0
for name in os.listdir(SH):
    if name.endswith('.png') and name[:-4] not in keep:
        os.remove(os.path.join(SH, name))
        removed += 1
for name in os.listdir(SH):
    if name.endswith('.tsv'):
        os.remove(os.path.join(SH, name))
print('переименовано', len(rename), 'удалено лишних снимков', removed)
print('осталось:', len([n for n in os.listdir(SH) if n.endswith('.png')]))