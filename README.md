# סורק אחריות

אפליקציית רשת (PWA) למעקב מכירות, אחריות ותיקונים לפי ברקוד.

- סריקה חיה במצלמה (html5-qrcode), מכירה מרובה, תיקונים, ווטסאפ ללקוח, ייצוא CSV.
- נתונים: Firebase Firestore תחת `users/{uid}/sales` ו-`users/{uid}/repairs`.
- כניסה: Firebase Auth (Google או אימייל וסיסמה).
- כללי אבטחה: `firestore.rules`.

הגדרות Firebase נמצאות ב-`FIREBASE_CONFIG` בתוך `index.html` (מפתח ה-Web של Firebase אינו סוד; ההגנה היא בכללי האבטחה).
