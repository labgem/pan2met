;; Export MetaCyc reactions and their names using PathwayTools lisp API
;; Usage:
;; # Launch Pathway-Tools Lisp API
;; $ pathway-tools -lisp
;; # Load the script
;; EC(1): (load "export_metacyc_reactions.lisp")
;; # By default the MetaCyc database is loaded,
;; # to use your own PGDB, run select-organism command with your PGDB id before the last main write-to-file command:
;; EC(2): (select-organism :org-id 'YOUR_PGDB_ID)
;; # Export reactions list to TSV file
;; EC(3): (write-to-file "reactions.list" (frame-table (all-rxns)))
;;

(in-package :ecocyc)
(select-organism :org-id 'meta)

(defun write-to-file (file content)
  "Write a string CONTENT into a file with filename FILE."
  (with-open-file (stream file
                          :direction :output ;; write to disk
                          :if-exists :supersede ;; overwrite
                          :if-does-not-exist :create)
    (write-sequence content stream)))

(defun common-name (frame)
  (get-slot-values frame 'names))

(defun frame-table (frame-list)
  ; body
  (format nil "~{~A~%~}"
  (loop for frame in frame-list
        for frame-name = (get-frame-name frame)
        collect
        (format nil "~A"
                frame-name))))
