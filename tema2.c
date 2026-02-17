/************************************************************
 * TEMA 2 – Algoritmi Paraleli și Distribuiți
 * Protocolul CHORD în MPI
 *
 * Studenții trebuie să implementeze:
 *   1. build_finger_table() - construirea finger table CHORD
 *   2. closest_preceding_finger() - rutarea logaritmică
 *   3. handle_lookup_request() - logica de lookup distribuit
 *   4. inițierea lookup-urilor locale
 *   5. service-loop-ul distribuit
 *
 * Ce este deja implementat:
 *   - citirea inputului
 *   - formarea inelului CHORD static
 *   - maparea ID -> rank
 *   - structurile de date CHORD
 *   - primitive pentru succesor, predecesor, ID-uri globale
 *
 * Tema se rezolvă STRICT folosind:
 *   - MPI_Send / MPI_Recv
 *   - mesaje cu tag-urile TAG_LOOKUP_REQ, TAG_LOOKUP_REP și TAG_DONE
 ************************************************************/

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define M 4 // 2^m = 16 ID-uri posibile
#define RING_SIZE 16
#define MAX_NODES 32
#define MAX_PATH 32

/************************************************************
 * Structuri CHORD
 ************************************************************/
typedef struct {
    int start;              // start[i] = (id + 2^i) mod 2^m
    int node;               // finger[i] = succesor(start)
} Finger;

typedef struct {
    int id;                 // ID CHORD al nodului curent
    int successor;          // succesorul în inel
    int predecessor;        // predecesorul în inel
    Finger finger[M];       // finger table-ul (de completat de voi)
} NodeState;

typedef struct {
    int initiator_id;       // cine a inițiat lookup-ul
    int current_id;         // nodul care procesează mesajul
    int key;                // cheia căutată
    int path[MAX_PATH];     // traseul lookup-ului
    int path_len;           // lungimea traseului
} LookupMsg;

/************************************************************
 * Tag-uri mesaje MPI
 ************************************************************/
enum {
    TAG_LOOKUP_REQ = 1,
    TAG_LOOKUP_REP,
    TAG_DONE
};

/************************************************************
 * Variabile globale utile
 ************************************************************/
int world_rank, world_size;
NodeState self;

int all_ids[MAX_NODES];      // ID CHORD pentru fiecare rank
int id_to_rank[RING_SIZE];   // mapare inversă: CHORD ID -> MPI rank
int sorted_ids[MAX_NODES];   // ID-uri sortate ale nodurilor din inel
int num_nodes;

/************************************************************
 * Funcții utile pentru interval circular CHORD
 ************************************************************/
int in_interval(int x, int start, int end) {
    if (start < end)
        return (x > start && x <= end);
    if (start > end)
        return (x > start || x <= end);
    return 1;   // intervalul acoperă tot cercul
}

/************************************************************
 * Construirea mapării rank -> id și id -> rank
 ************************************************************/
void build_id_maps() {
    for (int i = 0; i < RING_SIZE; i++)
        id_to_rank[i] = -1;

    for (int r = 0; r < world_size; r++) {
        int id = all_ids[r];
        if (id >= 0 && id < RING_SIZE)
            id_to_rank[id] = r;
    }
}

int rank_from_id(int id) {
    if (id < 0 || id >= RING_SIZE)
        return -1;
    return id_to_rank[id];
}

/************************************************************
 * Construirea inelului CHORD static
 ************************************************************/
int cmp_int(const void *a, const void *b) {
    return (*(int*)a - *(int*)b);
}

void build_global_ring() {
    num_nodes = world_size;

    for (int i = 0; i < num_nodes; i++)
        sorted_ids[i] = all_ids[i];

    qsort(sorted_ids, num_nodes, sizeof(int), cmp_int);

    for (int i = 0; i < num_nodes; i++) {
        int id = sorted_ids[i];
        int succ = sorted_ids[(i + 1) % num_nodes];
        int pred = sorted_ids[(i - 1 + num_nodes) % num_nodes];

        if (id == self.id) {
            self.successor = succ;
            self.predecessor = pred;
        }
    }
}

/************************************************************
 * Construirea finger table-ului – de completat de voi
 *
 * IMPORTANT:
 *  Tema folosește o variantă STATICĂ a CHORD, iar succesorul unei
 *  poziții "start" se caută EXCLUSIV în lista nodurilor existente,
 *  nu în întreg spațiul 0..RING_SIZE-1 (așa cum ar fi în CHORD real).
 *
 *  find_successor_simple() caută succesorul lui start[i] în sorted_ids[],
 *  care conține DOAR nodurile existente.
 ************************************************************/
int find_successor_simple(int key) {
    for (int i = 0; i < num_nodes; i++)
        if (sorted_ids[i] >= key)
            return sorted_ids[i];
    return sorted_ids[0]; // wrap-around
}

void build_finger_table() {

    /******************************************************
     * TODO 1 – de implementat de voi
     *
     * Atenție:
     *   - succesorul se caută doar în lista sorted_ids
     *   - inelul este static, deci finger table-ul este static
     *   - este parte OBLIGATORIE a temei
     ******************************************************/
    int power = 1;
    for (int i = 0; i < M; i++) {
        // Pozitia de start pentru finger-ul i: (n + 2^i) mod 2^m
        int start_val = (self.id + power) % RING_SIZE;
        
        // Retinem start-ul in tabel
        self.finger[i].start = start_val;
        
        // Determinam succesorul pentru aceasta pozitie
        self.finger[i].node = find_successor_simple(start_val);
        
        // Trecem la urmatoarea putere a lui 2
        power *= 2;
    }
}

/************************************************************
 * closest_preceding_finger – de implementat de voi
 *
 *  Această funcție returnează cel mai "mare" finger care
 *  se află strict în intervalul CHORD (self.id, key).
 *
 * Atenție:
 *    – Intervalul este unul circular și DESCHIS la self.id.
 *    – Finger-ul ales trebuie să ducă lookup-ul mai aproape
 *      de key în mod real.
 *    – Alegerea unui finger care nu produce progres (de ex.
 *      care se întoarce la self.id) poate duce la cicluri
 *      infinite și blocarea rutării.
 *
 *  Dacă niciun finger nu se potrivește, întoarceți succesorul.
 ************************************************************/
int closest_preceding_finger(int key) {

    /******************************************************
     * TODO 2 - de implementat de voi
     ******************************************************/
    for (int i = M - 1; i >= 0; i--) {
        int finger_node = self.finger[i].node;

        // Nu alegem nodul curent ca next hop
        if (finger_node == self.id) continue;

        // Finger-ul nu trebuie sa fie chiar cheia cautata 
        if (finger_node == key) continue;

        // Verificam daca finger_node e strict in intervalul circular (self.id, key)
        if (in_interval(finger_node, self.id, key)) {
            return finger_node;
        }
    }
    return self.successor;   // fallback
}

/************************************************************
 * handle_lookup_request – de implementat de voi
 *
 *   Aceasta este funcția esențială pentru rutare distribuită.
 *   Pașii corecți CHORD (tema simplificată):
 *
 *   1. Adăugați self.id în path.
 *   2. Dacă succesorul nostru este responsabil de key:
 *           - adăugați succesorul în path
 *           - trimiteți TAG_LOOKUP_REP către inițiator
 *   3. Altfel:
 *           - next = closest_preceding_finger(key)
 *           - trimiteți TAG_LOOKUP_REQ către closest_preceding_finger
 *
 ************************************************************/
void handle_lookup_request(LookupMsg *msg) {
    /******************************************************
     * TODO 3 – de implementat de voi
     ******************************************************/
    // Adaugam nodul curent in traseu, daca mai avem spatiu
    if (msg->path_len < MAX_PATH) {
        msg->path[msg->path_len++] = self.id;
    }
    
    // Verificam daca succesorul nostru este responsabil de key: key in (self.id, self.successor]
    if (in_interval(msg->key, self.id, self.successor)) {
        // Adaugam succesorul in traseu
        if (msg->path_len < MAX_PATH) {
            msg->path[msg->path_len++] = self.successor;
        }
        
        //  Trimitem raspunsul la initiator (id -> rank)
        int initiator_rank = rank_from_id(msg->initiator_id);
        MPI_Send(msg, sizeof(LookupMsg), MPI_BYTE, initiator_rank, TAG_LOOKUP_REP, MPI_COMM_WORLD);
    } else {
        // Daca nu suntem in intervalul final alegem urmatorul hop folosind finger table-ul
        int next_node = closest_preceding_finger(msg->key);
        // Actualizam current_id pentru a reflecta unde trimitem mai departe
        msg->current_id = next_node;
        // Forwardam cererea catre urmatorul nod
        int next_rank = rank_from_id(next_node);
        MPI_Send(msg, sizeof(LookupMsg), MPI_BYTE, next_rank, TAG_LOOKUP_REQ, MPI_COMM_WORLD);
    }
}

int main(int argc, char **argv) {

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    /******************************************************
     * Citire input
     ******************************************************/
    char fname[32];
    sprintf(fname, "in%d.txt", world_rank);
    FILE *f = fopen(fname, "r");
    if (!f) {
        fprintf(stderr, "Rank %d: cannot open %s\n", world_rank, fname);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    int nr_lookups;
    fscanf(f, "%d", &self.id);
    fscanf(f, "%d", &nr_lookups);

    int *lookups = malloc(nr_lookups * sizeof(int));
    for (int i = 0; i < nr_lookups; i++)
        fscanf(f, "%d", &lookups[i]);
    fclose(f);

    /******************************************************
     * Distribuirea ID-urilor tuturor nodurilor
     ******************************************************/
    MPI_Allgather(&self.id, 1, MPI_INT,
                  all_ids, 1, MPI_INT,
                  MPI_COMM_WORLD);

    build_id_maps();
    build_global_ring();
    build_finger_table();

    MPI_Barrier(MPI_COMM_WORLD);

    /************************************************************
     * TODO 4 - inițierea lookup-urilor locale
     *
     *    Pentru fiecare valoare Key citită din input:
     *       - construiți LookupMsg
     *       - trimiteți un mesaj de tip TAG_LOOKUP_REQ către propriul rank
     ************************************************************/
    // Initialize local lookups
    for (int k = 0; k < nr_lookups; k++) {
        LookupMsg req;
        // Initializam structura cu zero
        memset(&req, 0, sizeof(LookupMsg));
        
        // Completam campurile necesare
        req.initiator_id = self.id;
        req.current_id = self.id;
        req.key = lookups[k];
        req.path_len = 0;
        
        // Trimitem mesajul catre propriul rank pentru a incepe procesarea
        MPI_Send(&req, sizeof(LookupMsg), MPI_BYTE, world_rank, TAG_LOOKUP_REQ, MPI_COMM_WORLD);
    }
    free(lookups);

    /************************************************************
     * TODO 5 - service-loop distribuit
     *
     *    Scop:
     *       - primiți mesaje cu MPI_Recv()
     *       - procesați TAG_LOOKUP_REQ → handle_lookup_request()
     *       - procesați TAG_LOOKUP_REP → afișare + countdown local
     *       - trimiteți TAG_DONE tuturor când ați terminat
     *       - opriți loop-ul doar când primiți DONE de la toate nodurile
     ************************************************************/

    
    int lookups_remaining = nr_lookups;
    int done_count = 0;
    int done_sent = 0;
    
    // Daca acest nod nu are lookup-uri locale trimitem imediat DONE catre toate celelalte
    if (nr_lookups == 0) {
        LookupMsg dummy_msg;
        for (int r = 0; r < world_size; r++) {
            if (r != world_rank) {
                MPI_Send(&dummy_msg, sizeof(LookupMsg), MPI_BYTE, r, TAG_DONE, MPI_COMM_WORLD);
            }
        }
        done_sent = 1;
    }

    while (1) {
        // Verificam conditia de terminare:
        // Am primit DONE de la toate celalalte noduri
        // Nu mai avem lookup-uri locale de procesat
        if (done_count >= world_size - 1 && lookups_remaining <= 0) {
            break;
        }

        LookupMsg msg;
        MPI_Status status;
        // Asteptam orice mesaj de la orice sursa
        MPI_Recv(&msg, sizeof(LookupMsg), MPI_BYTE, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &status);
        
        switch (status.MPI_TAG) {
            case TAG_LOOKUP_REQ:
                // Daca am primit o cerere de lookup o procesam conform protocolului Chord
                handle_lookup_request(&msg);
                break;

            case TAG_LOOKUP_REP:
                // Am primit un raspuns final pentru un lookup initiat de noi
                if (msg.initiator_id == self.id) {
                    printf("Lookup %d:", msg.key);
                    for (int i = 0; i < msg.path_len; i++) {
                        printf(" %d", msg.path[i]);
                        if (i < msg.path_len - 1)
                            printf(" ->");
                    }
                    printf("\n");
                    fflush(stdout);
                    
                    lookups_remaining--;
                    
                    // Daca am terminat toate lookup-urile locale, anuntam pe ceilalti
                    if (lookups_remaining == 0 && !done_sent) {
                        for (int r = 0; r < world_size; r++) {
                            if (r != world_rank) {
                                MPI_Send(&msg, sizeof(LookupMsg), MPI_BYTE, r, TAG_DONE, MPI_COMM_WORLD);
                            }
                        }
                        done_sent = 1;
                    }
                }
                break;

            case TAG_DONE:
                // Un alt nod a terminat executia
                done_count++;
                break;
                
            default:
                break;
        }
    }
    
    MPI_Finalize();
    return 0;
}
