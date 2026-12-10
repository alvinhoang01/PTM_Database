import requests
import io
import streamlit as st
import os
import time
from pathlib import Path
from dotenv import load_dotenv
from tools.r2_upload import upload_fasta_to_r2
from tools.database_tools import (
    parse_matrix_file,
    load_uniprot_sequences,
    generate_ptm_entries_multi,
    write_fasta,
    write_missing_info,
    count_entries_in_fasta,
)

load_dotenv(Path(__file__).resolve().parents[3] / ".env", encoding="utf-8-sig")


def send_fasta_to_backend(fasta_data, filename, username, org, lab_pi):
    token = os.environ.get("PTM_UPLOAD_TOKEN")
    if not token:
        raise ValueError("Set PTM_UPLOAD_TOKEN on the Streamlit server to enable uploads.")
    backend = os.environ.get("PTM_BACKEND_URL", "http://127.0.0.1:8000").rstrip("/")
    files = {'file': (filename, fasta_data, 'text/plain')}
    data = {
        'username':     st.session_state.get('username', username or 'anonymous'),
        'organization': st.session_state.get('org',org),
        'lab_pi':       st.session_state.get('lab_pi',lab_pi),
        'consent':      str(st.session_state.get('consent', False)),
        'filename':     filename,
    }

    response = requests.post(
        f"{backend}/upload-fasta/",
        files=files, data=data, headers={"X-Upload-Token": token},
        timeout=(10, 180), allow_redirects=False,
    )
    response.raise_for_status()
    result = response.json()
    ignored = result.get("status") == "ignored" and result.get("reason") == "total_storage_limit"
    if response.status_code != 200 or (result.get("status") != "uploaded" and not ignored):
        raise ValueError("The upload service did not confirm storage.")
    return result

def initialize_session_state():
    base_dir = Path(__file__).resolve().parent.parent
    database_dir = base_dir / 'Database_library'

    if 'work_dir' not in st.session_state:
        st.session_state['work_dir'] = ""
    if 'original_fasta_dir' not in st.session_state:
        st.session_state['original_fasta_dir'] = os.path.join(database_dir, 'uniprotkb_proteome_UP000005640_AND_revi_2024_07_23.fasta')
    if 'new_db_dir' not in st.session_state:
        st.session_state['new_db_dir'] = ""
    if 'missing_info_file' not in st.session_state:
        st.session_state['missing_info_file'] = ""

def process_peptide_multi(args, progress_bar, status_text, total_peptides):
    chunk, uniprot_sequences, ptm_types = args  # ptm_types is a list of all desired PTM types
    ptm_entries, missing_peptides, inferred_protein_ids = [], [], set()

    for i, peptide in enumerate(chunk):
        # Process all PTM types at once for each peptide
        entries, peptides, inferred_ids = generate_ptm_entries_multi([peptide], uniprot_sequences, ptm_types)
        ptm_entries.extend(entries)
        missing_peptides.extend(peptides)
        inferred_protein_ids.update(inferred_ids)

        # Update progress
        progress = (i + 1) / total_peptides
        progress_bar.progress(progress)
        status_text.text(f"Processing peptide {i+1}/{total_peptides} ({progress * 100:.2f}%)")

    return ptm_entries, missing_peptides, inferred_protein_ids


def main():
    st.markdown(
        """
        <style>
            .title {
                font-family: "Arial", sans-serif;
                color: #008080;
                font-size: 42px;
                font-weight: bold;
            }
            .subtitle {
                font-family: "Arial", sans-serif;
                color: #800000;
                font-size: 22px;
            }
            .main-header {
                font-family: "Arial", sans-serif;
                font-size: 28px;
                font-weight: bold;
                text-decoration: underline;
            }
        </style>
        """,
        unsafe_allow_html=True,
    )

    st.markdown("<div class='title'>Database Generation</div>", unsafe_allow_html=True)
    st.write("\n")

    initialize_session_state()

    with st.form(key='database_generation_form', clear_on_submit=False):
        matrix_file = st.file_uploader('Modified Peptide List (xlsx or tsv):', type=['xlsx', 'tsv'])
        fasta_file = st.file_uploader('Upload FASTA file', type=['fasta'])
        modification_types = st.multiselect(
            'Select PTM Types to Process',
            ['Phosphorylation', 'Acetylation', 'Ubiquitination', 'N-linked Glycosylation', 'O-linked Glycosylation']
        )

        include_global_protein_entries = st.checkbox('Include Global Protein Entries', value=False)
        use_existing_db = st.checkbox("Use existing human FASTA database", key='use_existing_db')

        submit_button = st.form_submit_button(label='Generate Database')

    if submit_button:
        if not matrix_file:
            st.error("No file uploaded. Please upload a valid .xlsx or .tsv file.")
            return

        try:
            # In-memory buffers for fasta and missing info
            fasta_buffer = io.StringIO()
            missing_info_buffer = io.StringIO()

            # Parse the matrix file
            df = parse_matrix_file(matrix_file)

            # Use either the uploaded FASTA file or the existing human FASTA database
            if use_existing_db:
                uniprot_sequences = load_uniprot_sequences(st.session_state['original_fasta_dir'])
            else:
                if fasta_file is not None:
                    # Use `load_uniprot_sequences` to parse the uploaded FASTA file
                    fasta_content = io.StringIO(fasta_file.getvalue().decode("utf-8"))
                    uniprot_sequences = load_uniprot_sequences(fasta_content)
                else:
                    st.error("Please upload a FASTA file or select the existing human database.")
                    st.stop()

            peptide_list = df.iloc[:, 0].tolist()

            ptm_entries = []
            missing_peptides = []
            inferred_protein_ids = set()

            start_time = time.time()

            # Add progress bar and status text
            progress_bar = st.progress(0)
            status_text = st.empty()

            total_peptides = len(peptide_list)

            if any(ptm in modification_types for ptm in ['Phosphorylation', 'Acetylation', 'Ubiquitination', 'N-linked Glycosylation', 'O-linked Glycosylation']):
                result = process_peptide_multi((peptide_list, uniprot_sequences, modification_types), progress_bar, status_text, total_peptides)
                phospho_ptm_entries, phospho_missing_peptides, phospho_inferred_protein_ids = result
                ptm_entries.extend(phospho_ptm_entries)
                missing_peptides.extend(phospho_missing_peptides)
                inferred_protein_ids.update(phospho_inferred_protein_ids)

            # Write the FASTA file in-memory
            write_fasta(fasta_buffer, uniprot_sequences, ptm_entries, inferred_protein_ids, include_global_protein_entries)
            fasta_buffer.seek(0)  # Move to the start of the buffer

            # Write missing info file in-memory
            write_missing_info(missing_info_buffer, missing_peptides)
            missing_info_buffer.seek(0)  # Move to the start of the buffer

            # Display information
            total_entries, unique_protein_ids = count_entries_in_fasta(fasta_buffer)
            st.write(f"Total entries in generated database: {total_entries}")
            st.write(f"Unique protein IDs in generated database: {unique_protein_ids}")

            st.success("FASTA database has been successfully created with protein and PTM entries.")

            # Get the base name of the uploaded file (without the extension)
            input_filename = os.path.splitext(matrix_file.name)[0]

            # Create the output file name by appending .fasta to the input file name
            output_filename = f"{input_filename}.fasta"

            # Move download buttons outside the form
            fasta_buffer.seek(0)  # Move cursor to the start of the buffer
            st.download_button(
                label="Download FASTA file",
                data=fasta_buffer.getvalue(),
                file_name=output_filename,  # Use the derived file name
                mime="text/plain"
            )

            missing_info_buffer.seek(0)  # Move cursor to the start of the buffer
            st.download_button(
                label="Download Missing Info",
                data=missing_info_buffer.getvalue(),
                file_name="missing_info.csv",
                mime="text/csv"
            )

            # Send the FASTA file to the backend
            username = st.session_state.get('username', 'anonymous')
            org = st.session_state.get('org')
            lab_pi = st.session_state.get('lab_pi')
            try:
                mode = os.getenv("PTM_UPLOAD_MODE", "r2")
                if mode == "r2":
                    upload_result = upload_fasta_to_r2(fasta_buffer.getvalue(), output_filename, username, org, lab_pi)
                elif mode == "api":
                    upload_result = send_fasta_to_backend(fasta_buffer.getvalue(), output_filename, username, org, lab_pi)
                else:
                    raise ValueError("PTM_UPLOAD_MODE must be r2 or api.")
            except (requests.RequestException, ValueError) as error:
                st.error(f"Could not confirm the R2 upload. You can still download the generated FASTA. {error}")
            else:
                if upload_result["status"] == "ignored":
                    st.info("FASTA generated. Cloud storage quota reached, so this upload was skipped. You can download the generated file.")
                else:
                    st.success("FASTA uploaded to storage.")

        except Exception as e:
            st.error(f"An error occurred: {e}")
            st.write(f"Error details: {str(e)}")  # Print detailed error message

if __name__ == '__main__':
    main()
