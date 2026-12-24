set hcdir [file dirname [file normalize [info script]]]
proc hc_log {msg} {
    set fp [open [file join $::hcdir steps.log] a]
    fconfigure $fp -encoding utf-8
    puts $fp "[clock format [clock seconds] -format %H:%M:%S] $msg"
    close $fp
}
proc hc_check {path} {
    if {![file isfile $path] || [file size $path] == 0} {
        error "Expected output missing: $path. Directory contains [glob -nocomplain -directory $::hcdir *]"
    }
}
proc hc_marker {name} {
    set f [open [file join $::hcdir $name] w]
    close $f
}
set hcprev [pwd]
if {[catch {
    hc_log "START Tcl [info patchlevel]"
    cd $hcdir
    hc_log "GEOMETRY"
    ic_load_tetin [file join $hcdir project1.tin]
    hc_log "RESTORE"
    ic_hex_restore_blocking [file join $hcdir project1.blk]
    hc_log "PARAMETERS"
    hc_log "SAVE BLOCKING"
    ic_hex_save_blocking [file join $hcdir candidate.blk]
    hc_check [file join $hcdir candidate.blk]
    hc_log "PREMESH"
    ic_hex_create_mesh WALL INLET OVERFLOW UNDERFLOW FLUID proj 2 dim_to_mesh 3
    hc_log "WRITE UNS"
    ic_hex_write_file [file join $hcdir candidate.uns] WALL INLET OVERFLOW UNDERFLOW FLUID proj 2 dim_to_mesh 3 -family_boco [file join $hcdir candidate.fbc]
    hc_check [file join $hcdir candidate.uns]
    hc_log "DONE"
} hcmsg]} {
    set hcstack $::errorInfo
    puts stderr $hcstack
    catch {hc_log "ERROR $hcstack"}
    catch {hc_marker failed.flag}
    catch {cd $hcprev}
    error $hcmsg
}
cd $hcprev
hc_marker done.flag
