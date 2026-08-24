# Import SeqIO for reading and writing biological sequence files
from Bio import SeqIO
# Import motifs for motif analysis
from Bio import motifs
# Import Seq for sequence operations
from Bio.Seq import Seq
# Import csv for CSV report generation
import csv
# Import matplotlib for graph generation
import matplotlib
# Agg backend saves graph as image file without opening graph window
matplotlib.use("Agg")
# pyplot is used to create graph
import matplotlib.pyplot as plt
# ===============================
# PROJECT TITLE
# ===============================
print("SMART BIOSEQUENCE ANALYZER")
# ===============================
# STEP 1: FILE TYPE SELECTION
# ===============================
while True:
 print("\nChoose File Type")
 print("1. FASTA File")
 print("2. GenBank File")
# Take file type choice from user
 choice = input("Enter your choice: ")
# FASTA option
 if choice == "1":
    file = "seq.fasta"
    file_type = "fasta"
    break
# GenBank option
 elif choice == "2":
    file = "sequence.gb"
    file_type = "genbank"
    break
# Wrong choice
 else:
    print("Wrong Choice")

# ===============================
# STEP 2: FILTERING INPUT
# ===============================
print("\n===== FILTERING INPUT =====")
# Minimum sequence length
min_length = int(input("Enter minimum sequence length: "))
# Minimum GC content
min_gc = int(input("Enter minimum GC content: "))
# ===============================
# STEP 3: MOTIF INPUT
# ===============================
print("\n===== MOTIF INPUT =====")
# Empty motif list
instances = []
# Number of motifs
n = int(input("How many motif instances do you want to enter? "))
# Motif input loop
for i in range(n):
    # Convert motif into uppercase sequence
    s = Seq(input("Enter motif instance: ").upper())
    # First motif becomes reference length
    if i == 0:
        motif_length = len(s)
        instances.append(s)
    # Add only same length motifs
    elif len(s) == motif_length:
        instances.append(s)
    # Different length motifs rejected
    else:
        print("Wrong length, motif not added")
# Create motif object
m = motifs.create(instances)
# Print motif data
print("\nMotif Instances:")
print(m)
print("\nConsensus Sequence:")
print(m.consensus)
print("\nCounts Matrix:")
print(m.counts)
# ===============================
# STEP 4: VARIABLES
# ===============================
# Total sequence counter
count = 0
# Store filtered sequences
filtered_records = []
# Store GC values for graph
gc_values = []
# Store sequence IDs for graph
seq_names = []
# ===============================
# STEP 5: OPEN CSV REPORT
# ===============================
# with open automatically closes file
with open("sequence_reports.csv", "w", newline="") as csv_file:
    # Create CSV writer object
    writer = csv.writer(csv_file)
    # CSV headings
    writer.writerow([
        "ID",
        "Description",
        "Length",
        "A",
        "T",
        "G",
        "C",
        "N",
        "GC%",
        "GC Category"
    ])
    # ===============================
    # STEP 6: GENBANK CSV REPORT
    # ===============================
    # Only for GenBank files
    if file_type == "genbank":
        gb_file = open("genbank_cds_report.csv", "w", newline="")
        gb_writer = csv.writer(gb_file)
        # GenBank CSV headings
        gb_writer.writerow([
            "Record ID",
            "Gene",
            "Product",
            "CDS Location"
        ])
    print("\n=========== OUTPUT START ===========")
    # ===============================
    # STEP 7: MAIN SEQUENCE LOOP
    # ===============================
    # Read sequences one by one
    for record in SeqIO.parse(file, file_type):
        # Increase sequence count
        count = count + 1
        #print("\n===================================")
        print("\nSequence Number:", count)
        print("ID:", record.id)
        print("Description:", record.description)
        # Store sequence
        seq = record.seq
        print("Length:", len(seq))
        print("First 50 Bases:", seq[:50])
        # ===============================
        # STEP 8: NUCLEOTIDE COUNTING
        # ===============================
        # Count nucleotide bases
        A = seq.count("A")
        T = seq.count("T")
        G = seq.count("G")
        C = seq.count("C")
        N = seq.count("N")
        print("\nNucleotide Count")
        print("A:", A)
        print("T:", T)
        print("G:", G)
        print("C:", C)
        print("N:", N)
        # ===============================
        # STEP 9: GC CONTENT
        # ===============================
        # Calculate GC percentage
        gc = (G + C) / len(seq) * 100
        # Round value
        gc = round(gc, 2)
        print("\nGC Content:", gc, "%")
        # Save data for graph
        gc_values.append(gc)
        seq_names.append(record.id)
        # ===============================
        # STEP 10: GC CLASSIFICATION
        # ===============================
        # High GC
        if gc > 60:
            category = "High GC Sequence"
        # Medium GC
        elif gc >= 40:
            category = "Medium GC Sequence"
        # Low GC
        else:
            category = "Low GC Sequence"
        print("GC Category:", category)
        # ===============================
        # STEP 11: REVERSE COMPLEMENT
        # ===============================
        print("\nReverse Complement Motifs")
        # Reverse complement motifs
        r = m.reverse_complement()
        print(r)
        print("\nFirst 50 bases of Reverse Complement Sequence")
        # Reverse complement sequence
        print(seq.reverse_complement()[:50])
        # ===============================
        # STEP 12: GENBANK FEATURES
        # ===============================
        # Run only for GenBank files
        if file_type == "genbank":
            print("\nGenBank Features")
            print("Total Features:", len(record.features))
            # Loop through GenBank features
            for feature in record.features:
                # Extract CDS features only
                if feature.type == "CDS":
                    # Default values
                    gene = "Not Available"
                    product = "Not Available"
                    # Extract gene name
                    if "gene" in feature.qualifiers:
                        gene = feature.qualifiers["gene"][0]
                    # Extract product name
                    if "product" in feature.qualifiers:
                        product = feature.qualifiers["product"][0]
                    print("CDS Location:", feature.location)
                    print("Gene:", gene)
                    print("Product:", product)
                    # Write GenBank data into CSV
                    gb_writer.writerow([
                        record.id,
                        gene,
                        product,
                        str(feature.location)
                    ])
        # ===============================
        # STEP 13: FILTERING
        # ===============================
        # Apply filtering conditions
        if len(seq) >= min_length and gc >= min_gc:
            filtered_records.append(record)
            print("\nSequence Passed Filtering")
        # ===============================
        # STEP 14: WRITE CSV DATA
        # ===============================
        # Save sequence data into CSV
        writer.writerow([
            record.id,
            record.description,
            len(seq),
            A,
            T,
            G,
            C,
            N,
            gc,
            category
        ])
    # Close GenBank CSV file
    if file_type == "genbank":
        gb_file.close()
# ===============================
# STEP 15: WRITE FILTERED FASTA
# ===============================
# Save filtered sequences into FASTA file
count2 = SeqIO.write(
    filtered_records,
    "filtered_output.fasta",
    "fasta"
)
# ===============================
# STEP 16: CREATE GC GRAPH
# ===============================
# Create graph only if sequences exist
if len(seq_names) > 0:
    # Create bar graph
    plt.bar(seq_names, gc_values)
    # X-axis label
    plt.xlabel("Sequence ID")
    # Y-axis label
    plt.ylabel("GC Content (%)")
    # Graph title
    plt.title("GC Content Analysis")
    # Rotate labels for readability
    plt.xticks(rotation=45)
    # Adjust spacing
    plt.tight_layout()
    # Save graph into project folder
    plt.savefig("gc_graph.png")
    print("GC Graph Created")
# ===============================
# STEP 17: FINAL OUTPUT
# ===============================
print("\nTotal Filtered Sequences:", count2)
print("Filtered FASTA File Created")
print("Sequence CSV Report Created")
# Print only for GenBank
if file_type == "genbank":
    print("GenBank CDS Report Created")
print("\nTotal Sequences:", count)
print("\nPROGRAM END")